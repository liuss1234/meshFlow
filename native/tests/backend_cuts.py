"""Produce true same-location polyMesh cuts for 05 and 06. No CAD reconstruction."""
import sys
from pathlib import Path
from backend_matrix import load
from backend_report import records
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'examples'/'fan8025'))
from sections import section,paint,base,B,R,ink,muted,teal,plt
from readfoam import foam


def rotated(path):
    p,*rest=foam(path);return (p[:,[0,2,1]]*np.array([1.,-1.,1.]),*rest)


def main(root):
    import sections
    sections.foam=rotated;inventory={(x['profile'],x['model']):Path(x['path']) for x in load(root/'inventory.json') if x['mode']=='prism' and x['status']!='unsupported'}
    reg={(x['profile'],x['case']):x for x in records(root/'zones/regions.csv')}
    for model,z,x,y,w,h,scale,caption in [('06-sbend',.137,55,20,58,29,5,'06　S 弯管'),('05-obstacle',150.137,325,40,48,24,5,'05　障碍物顶角')]:
        tab=[load(root/'inspection'/(a+'-'+model+'-prism.json')) for a in 'AC'];assert tab[0]['skin_sha256']==tab[1]['skin_sha256']
        fig=base(caption+'  |  冻结层顶换填芯',f'Z = {z:g} mm · 同一平面的真实 X–Y 截面。数值为整个流体域，紫色标出使用完整多边形顶面的相邻核心。')
        fig.texts[-1].set_text('STEP    /    MeshFlow')
        for i,(a,title) in enumerate([('A','A   Gmsh Delaunay'),('C','C   独立 Netgen')]):
            d=inventory[a,model]/'mesh';s=section(d,-z,True);u=[.036,.518][i];q=tab[i];g=reg[a,model+'/prism']
            fig.text(u,.822,title,fontproperties=B,color=ink,size=12);fig.text(u+.445,.822,f"完整共面面积 {q['shared_area_pct']:.2f}%   /   R95 {q['r_area_p95']:.2f}",fontproperties=R,color=teal,ha='right',size=10)
            paint(fig,[u,.423,.445,.376],s,x,y,w,h,scale,.32,True)
            zoom=(45.,20.,10.,5.,1.) if model=='06-sbend' else (320,40,14,7,2.)
            paint(fig,[u,.045,.445,.376],s,*zoom,.52,True)
            fig.text(u,.019,f"非正交 >65°：全区 {g['all65']}    /    层顶 {g['cap65']}    /    核心之间 {g['back65']}    ·    >80° {g['all80']}",fontproperties=R,color=muted,size=9)
        fig.savefig(root/(model+'.png'));plt.close(fig)
if __name__=='__main__':main(Path(sys.argv[1]))
