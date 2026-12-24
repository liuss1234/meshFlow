"""QFlux native handoff, run in two fresh pyQFlux processes; never starts a solver.

MF_ASSEMBLY points at the directory from assemble.py. Set MF_ACTION to 'save'
then 'readback'. A successful command must leave the corresponding JSON receipt.
"""
import hashlib
import json
import os
from pathlib import Path

from qfxPyApi import qxcmd
from qfxPyApi.qxmod.runtime import getActiveModel
from qfxPyApi.qxmod.boundary import CBCWall, CBCInterfaceBoundary


def check(ok, message):
    if not ok:
        raise RuntimeError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def record(path, obj):
    with path.open('x', encoding='utf8') as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)


def inventory(model, data):
    result = dict(zones={}, boundaries={}, regions=[], pid=os.getpid())
    expected = data['regions']
    lookup = {}
    for r in model.regionMng:
        result['regions'].append({'name':r.name, 'zone_ids':list(r.zoneIds),'motions':len(r.motions)})
    for z in model.qxZoneMng:
        check(z.name in expected and z.name not in result['zones'], 'unexpected zone '+z.name)
        src = expected[z.name]
        surfaces = {z.surface(i).name:z.surface(i).count for i in range(z.surfaceCount)}
        box = [v for pair in zip(*src['bbox_m']) for v in pair]
        check(len(surfaces)==z.surfaceCount and surfaces == src['boundaries'],
              'boundary names/face counts changed: '+z.name+' '+str(surfaces))
        check((z.cellCount,z.pointCount)==(src['cells'],src['nodes']), 'cell/node mismatch: '+z.name)
        check(len(z.aabb)==6 and all(abs(x-y)<1e-9 for x,y in zip(z.aabb,box)), 'SI bounds: '+z.name)
        lookup[z.id] = z.name
        result['zones'][z.name] = dict(id=z.id,cells=z.cellCount,nodes=z.pointCount,
                                        bbox_m=list(z.aabb),surfaces=surfaces)
    check(set(result['zones'])==set(expected), 'zone missing')
    check(len(result['regions'])==1 and set(result['regions'][0]['zone_ids'])==set(lookup),'zone membership')
    for b in model.boundaryMng:
        zone = lookup[b.zoneId]
        check(b.name not in result['boundaries'] and b.name in expected[zone]['boundaries'],
              'wrong owner or duplicate: '+b.name)
        c = b.bCondition
        result['boundaries'][b.name] = dict(id=b.id,zone=zone,faces=expected[zone]['boundaries'][b.name],
            condition=type(c).__name__,paired=bool(c.isPaired()),partner_id=c.surfaceId,
            mergeable=bool(c.pri.mergeable) if isinstance(c,CBCInterfaceBoundary) else None)
    check(len(result['boundaries'])==sum(len(e['boundaries']) for e in expected.values()), 'boundary missing')
    return result


def verify(report, data, settings):
    bs = report['boundaries']
    partners = {}
    required = set()
    for entry in data['interfaces']:
        a,b = entry['names']
        check(a not in partners and b not in partners and a!=b, 'repeated interface endpoint')
        partners[a], partners[b] = b, a
        required.add(tuple(sorted([bs[a]['id'],bs[b]['id']])))
    for name, b in bs.items():
        kind = {'inlet':'CBCPressInlet','outlet':'CBCPressOutlet'}.get(name,
               'CBCInterfaceBoundary' if name in partners else 'CBCWall')
        check(b['condition']==kind and b['paired']==(name in partners), 'wrong category: '+name)
        if name in partners:
            check(b['partner_id']==bs[partners[name]]['id'] and not b['mergeable'], 'wrong pairing: '+name)
    pairs = settings.get('interfaceGroup',[])
    actual = {tuple(sorted(i['sideA'] + i['sideB'])) for i in pairs
              if len(i['sideA'])==len(i['sideB'])==1}
    check(actual == required and len(actual)==len(pairs), 'persistent interface groups differ')
    check(report['regions'][0]['name']=='fluid' and report['regions'][0]['motions']==0, 'unexpected region/motion')
    report.update(interface_groups=pairs, mesh_sha256=data['mesh_sha256'], verified=True, solved=False)


def main():
    folder = Path(os.environ['MF_ASSEMBLY']).resolve()
    mode = os.environ['MF_ACTION']
    check(mode in ('save','readback'), 'MF_ACTION: save or readback')
    path = folder/'fan8025.qfx'
    cgns = folder/'fan8025.cgns'
    data = json.loads((folder/'inventory.json').read_text(encoding='utf8'))
    check(data['units']=='m' and digest(cgns)==data['mesh_sha256'], 'CGNS changed')
    check(not (folder/('qflux-'+mode+'.json')).exists(), 'receipt already exists')
    if mode=='save':
        check(not path.exists(), 'do not overwrite a QFX project')
        qxcmd.ICmdImportMesh([str(cgns)])
        m = getActiveModel()
        original = inventory(m,data)
        record(folder/'qflux-import.json',original)
        for name,b in original['boundaries'].items():
            if name not in ('inlet','outlet'):
                check(b['condition'] not in ('CBCPressInlet','CBCPressOutlet'), 'false pressure BC: '+name)
        qxcmd.ICmdSetRegionName(m.regionMng[0].id,'fluid')
        ids = {b.name:b.id for b in m.boundaryMng}
        keep = []
        for name in ids:
            if name.startswith('wall_'):
                c = CBCWall()
            elif name.startswith('interface_'):
                c = CBCInterfaceBoundary()
                pri = c.pri; pri.mergeable = False; c.pri = pri
                keep.append(pri)
            else:
                # Leave QFlux's inlet/outlet placeholders alone. No operating data supplied.
                continue
            qxcmd.ICmdSetBoundaryCondition(name,c)
            keep.append(c)
        for entry in data['interfaces']:
            a,b = entry['names']
            c = CBCInterfaceBoundary()
            pri = c.pri; pri.mergeable = False; c.pri = pri
            c.surfaceId = ids[b]
            qxcmd.ICmdSetBoundaryPaired(a,b,c)
            keep.extend([c,pri])
    else:
        saved = json.loads((folder/'qflux-save.json').read_text(encoding='utf8'))
        check(saved['qfx_sha256']==digest(path) and saved['pid']!=os.getpid(), 'read back in a fresh process')
        arg = qxcmd.ICmdOpenCaseParameter(); arg.caseFile = str(path); arg.onlyLoadCase = True
        qxcmd.ICmdOpenCase(arg)
    result = inventory(getActiveModel(),data)
    settings = folder/('settings-'+mode+'.json')
    qxcmd.ICmdExportCaseJson(str(settings))
    verify(result,data,json.loads(settings.read_text(encoding='utf-8-sig')))
    if mode=='save':
        param = qxcmd.ICmdSaveCaseParameter()
        param.caseFile = str(path); param.fileType = 1
        param.persistence = qxcmd.ESaveCasePersistence.ProjectFile
        qxcmd.ICmdSaveCase(param)
        check(path.is_file() and path.stat().st_size>0, 'QFX not saved')
    result['qfx_sha256'] = digest(path)
    record(folder/('qflux-'+mode+'.json'),result)
    print('Verified',mode,len(result['zones']),'zones',len(result['boundaries']),'boundaries',
          len(result['interface_groups']),'pairs; NO SOLVE',flush=True)


main()
