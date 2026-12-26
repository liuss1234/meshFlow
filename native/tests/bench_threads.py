"""Interleaved CLI benchmark. The generation and frozen-mesh checks are separate."""
import argparse, ctypes, hashlib, json, os, statistics, subprocess, time
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def measure(command, log):
    with log.open('xb') as stream:
        start = time.perf_counter()
        with subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT) as proc:
            if proc.wait(timeout=240):
                raise RuntimeError(f'failed: {log}')
            elapsed = time.perf_counter() - start
            cpu = None
            if os.name == 'nt':
                fields = [ctypes.c_ulonglong() for _ in range(4)]
                if ctypes.windll.kernel32.GetProcessTimes(ctypes.c_void_p(int(proc._handle)),
                                                         *(ctypes.byref(x) for x in fields)):
                    cpu = (fields[2].value + fields[3].value) * 1e-7
    return elapsed, cpu


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ('exe', 'recipe', 'polymesh', 'output'):
        ap.add_argument(name, type=Path)
    ap.add_argument('--repeats', type=int, default=3)
    args = ap.parse_args()
    dest = args.output
    dest.mkdir(parents=True, exist_ok=False)
    data = dict(executable=sha(args.exe), recipe=sha(args.recipe), mesh={f:sha(args.polymesh/f)
                for f in ('points','faces','owner','neighbour','boundary')}, runs=[])
    for mode in ('run', 'quality'):
        for rep in range(-1, args.repeats):
            for n in ([1] if rep < 0 else ([1,2,4,8] if rep%2==0 else [8,4,2,1])):
                stub = dest / f'{mode}-{rep}-{n}'
                cmd = [args.exe, mode]
                if mode == 'run':
                    cmd += [args.recipe, stub]
                    report = stub/'quality_checks.json'
                else:
                    report = stub.with_suffix('.json')
                    cmd += [args.polymesh,'--json',report]
                wall,cpu = measure(cmd+['--threads',str(n)],stub.with_suffix('.log'))
                row = dict(mode=mode, rep=rep, threads=n, wall=wall, cpu=cpu, quality_sha256=sha(report))
                if mode == 'run':
                    backend = json.loads((stub/'manifest.json').read_bytes())['stats']['meshing']['backend']
                    row.update(actual=backend.get('threads'), parent=backend.get('parent_sha256'),
                               meshing=backend.get('meshing_seconds'))
                data['runs'].append(row)
                (dest/'measurements.json').write_text(json.dumps(data,indent=2),encoding='utf8')
        for n in (1,2,4,8):
            rows = [x for x in data['runs'] if x['rep']>=0 and x['mode']==mode and x['threads']==n]
            median = statistics.median(x['wall'] for x in rows)
            if n==1: base=median
            print(mode,n,round(median,4),round(base/median,3),flush=True)
    if len({r['quality_sha256'] for r in data['runs'] if r['mode']=='quality'})!=1:
        raise RuntimeError('frozen mesh produced inconsistent reports')


if __name__ == '__main__':
    main()
