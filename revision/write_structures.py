from ase.build import bulk, surface
from ase.io import write
from pathlib import Path
out=Path('revision/structures'); out.mkdir(parents=True,exist_ok=True)
al=bulk('Al','fcc',a=4.05,cubic=True); zn=bulk('Zn','hcp',a=2.665,c=4.947)
write(out/'Al_fcc_bulk.cif',al); write(out/'Zn_hcp_bulk.cif',zn)
for name,host,hkls in [('Al',al,[(1,1,0),(1,0,1),(1,1,2),(1,2,1),(2,1,1)]),('Zn',zn,[(1,1,0),(1,0,0),(0,0,1),(1,0,1),(1,1,2),(2,1,1)])]:
    for h in hkls:
        slab=surface(host,h,layers=3,periodic=True)
        write(out/f'{name}_slab_{"".join(map(str,h))}.cif',slab)
print('written',len(list(out.glob('*.cif'))),'files')
