"""Rebuild all 16 figure sets from the bundled local records. No MD or network requests."""
import os,sys,subprocess,time,argparse
from pathlib import Path
from common import verified,R
def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled. Omit -O and PYTHONOPTIMIZE.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--numbers-only',action='store_true',help='Recompute numerical data, tables and checks only')
    opt=parser.parse_args()
    check=verified();print(f'Validated {check} input checksums.',flush=True)
    jobs=['structure','context','landscape','window_consistency','kinetics','joint_tests','design','smooth_control','robust_profile','threshold_table','validate']
    if not opt.numbers_only:jobs+=['main_figures','supp_figures','response_figures']
    for j in jobs:
        start=time.perf_counter()
        process=subprocess.run([sys.executable,'-B',str(R/'analysis'/(j+'.py'))],cwd=R,check=True)
        print(f'{j} completed in {time.perf_counter()-start:.1f} s',flush=True)
    if not opt.numbers_only:
        for suffix in ['pdf','svg']:
            files=list((R/'figures').glob('Fig*.'+suffix))
            if len(files)!=16 or any(x.stat().st_size<2500 for x in files):raise RuntimeError('Figure outputs incomplete')
    print('Pass. Numerical data in source_data/. Recompile LaTeX separately.')
if __name__=='__main__':main()
