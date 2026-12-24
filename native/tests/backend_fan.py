"""Verify a complete 8025 backend_matrix --fan profile without borrowing other zones.
The exported polyMesh and VTK are the source. Never construct a four-zone mesh
unless the four original generation, verification and quality receipts all pass.
"""
import argparse,sys,subprocess,os,shutil,json,time,traceback
from pathlib import Path
from backend_matrix import load,save,digest
from compare_caps import caps
ex=Path(__file__).resolve().parents[1]/'examples'/'fan8025'
if ex.is_dir():sys.path.insert(0,str(ex))
import verify,assemble,sections,audit_zones,growth_audit,cap_export


def fig(out,ref,new,z,good):
    rotor=z=='blades';y=-10.5 if rotor else -22.35
    title='叶片棱柱层与多面体核心' if rotor else '静子支架与多面体核心'
    sub=f'由实际 polyMesh 面环剖切 · Y = {y:g} mm · 尺寸目标相同，不保证单元数相同。'
    f=sections.base('8025   |   '+title,sub)
    for k,(job,label) in enumerate(((ref,'基线 · jointcaps'),(new,'独立 Netgen 体填充'))):
        x=[.035,.526][k];q=load(job/'quality_checks.json');num=q['topology']['cells'];status=q['status']
        f.text(x,.827,label,fontproperties=sections.B,color=sections.ink,size=12)
        f.text(x+.432,.827,f'{num:,} 单元   /   {status}',fontproperties=sections.R,color=sections.teal if q['pass'] else sections.red,size=10.5,ha='right')
        data=sections.section(job,y,rotor)
        if rotor:
            sections.paint(f,[x,.44,.432,.36],data,-22.76,15.55,5.5,2.7,1,.55,True)
            sections.paint(f,[x,.061,.432,.36],data,-1.45,-19,4,1.96,.5,.55,True)
        else: sections.paint(f,[x,.073,.432,.734],data,0,0,83,83,10)
        del data
    f.text(.035,.018,'绿色：棱柱层　紫色：接触完整层顶的核心单元　橙色：收口过渡' if rotor else '同一 STEP 和分区，灰色为空白区。',fontproperties=sections.R,color=sections.muted,size=10)
    if not good:f.text(.96,.018,'未通过独立验收，仅供定位',ha='right',fontproperties=sections.B,color=sections.red,size=10)
    f.savefig(out/(z+'.png'));sections.plt.close(f)


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('job',type=Path);ap.add_argument('origin',type=Path);ap.add_argument('profile',choices=['C']);ap.add_argument('--watch',action='store_true');a=ap.parse_args()
    if not __debug__:raise RuntimeError('assertions required')
    folder=a.job.resolve();out=folder/('verified-'+a.profile);out.mkdir(exist_ok=False)
    exe=Path(load(folder/'engine.json')['exe']);assert digest(exe)==load(folder/'engine.json')['engine_sha256']
    all_ok=True;results={};zones={};deadline=time.monotonic()+8300
    for z in ['inlet','stator','outlet','blades']:
        k=folder/a.profile/('8025-'+z)/('prism' if z=='blades' else 'poly');src=k/'mesh';ref=a.origin/('blades' if z=='blades' else 'run/'+z)
        while a.watch and not (k/'receipt.json').exists() and time.monotonic()<deadline:time.sleep(15)
        r=load(k/'receipt.json');rec=results[z]=dict(status=r['status'],seconds=r.get('seconds'),check_exit=r.get('check_exit'),verified=False)
        if not (src/'manifest.json').is_file():rec['error']=r.get('reason','not generated');all_ok=False;save(out/'data.json',results);continue
        manifest=load(src/'manifest.json');q=load(src/'quality_checks.json');m=q['metrics'];t=q['topology'];b=manifest['stats']['meshing']['backend']
        assert manifest['input_sha256']==load(ref/'manifest.json')['input_sha256']==r['model_sha256']
        before=load(ref/'recipe.json');after=load(src/'recipe.json');after.pop('backend');assert before==after
        rec.update(cells=t['cells'],faces=t['faces'],types=t['cell_types'],max_angle=m['max_non_orthogonality'],min_m3=m['min_cell_volume'],reversed=t['orientation_errors'],negative=m['negative_volumes'],unclosed=t['non_closed_cells'],skew=m['max_skewness'],weight=m['min_face_weight'],skin=b.get('skin_sha256'),frozen=b.get('fill',{}).get('frozen_verified'),peak_mib=r.get('cli_peak_mib'))
        if z=='blades':
            w=q['wall_layers'];main=[w['face_'+str(j+10*i)] for i in range(7) for j in [28,30]]
            rec.update(coverage_pct=100*sum(i['full_layer_area_m2'] for i in main)/sum(i['wall_area_m2'] for i in main),worst_pct=100*min(i['coverage'] for i in main))
        try:
            copy=out/z;shutil.copytree(src,copy);zones['rotor' if z=='blades' else z]=copy
            root=Path.cwd()
            try:
                os.chdir(k);rec['verified']=bool(verify.verify(copy,exe))
            finally:os.chdir(root)
            rec.update(caps(copy))
        except Exception as e:rec.update(verified=False,error=repr(e));traceback.print_exc()
        if z in ('blades','stator'):
            try:fig(out,ref,src,z,rec['verified'])
            except Exception as e:rec['slice_error']=repr(e);traceback.print_exc()
        all_ok &= rec['verified'] and r['check_exit']==0 and r['run_exit']==0
        print(z,rec,flush=True);save(out/'data.json',results)
    if not all_ok:raise SystemExit('Incomplete or failed zones: assembly withheld')
    assemble.assemble(zones,out/'QFlux',exe);audit_zones.audit(out/'QFlux')
    save(out/'QFlux/growth.json',growth_audit.measure(out/'QFlux'));save(out/'cap.json',cap_export.check(out))
    print('Validated four-zone CGNS',flush=True)
if __name__=='__main__':main()
