"""Two fixed axial cuts through four-zone CGNS; use actual NGON centroid fans."""
from pathlib import Path
import json,sys
from zones_report import frame,plt,Patch,PALETTE,ZH,LineCollection,sections,xyz,h5py,np,Rectangle


def cuts(p,off,conn,z):
    a=p[conn];b=np.roll(a,-1,axis=0);b[off[1:]-1]=a[off[:-1]]
    c=np.add.reduceat(a,off[:-1],axis=0)/np.diff(off)[:,None]
    c=np.repeat(c,np.diff(off),axis=0)
    count=(a[:,2]>z).astype('int8')+(b[:,2]>z)+(c[:,2]>z)
    mask=(count>0)&(count<3)
    t=np.stack([v[mask] for v in [a,b,c]],axis=1);u=np.roll(t,-1,axis=1)
    hit=(t[:,:,2]>z)!=(u[:,:,2]>z);a=t[hit];b=u[hit]
    return (a[:,:2]+(b[:,:2]-a[:,:2])*((z-a[:,2])/(b[:,2]-a[:,2]))[:,None]).reshape(-1,2,2)


def draw(old,new,out):
    growth=[json.loads((f/'growth.json').read_text()) for f in [old,new]]
    worst=growth[0]['interfaces']['-19']['worst_contact'];x=worst['x_mm'];z=worst['z_mm']
    fig,axs=plt.subplots(2,2,figsize=(14,8.5),dpi=145,facecolor='white')
    fig.subplots_adjust(left=.05,right=.978,bottom=.085,top=.835,hspace=.29,wspace=.14)
    fig.text(.049,.946,'转静接口  |  实际网格剖切',weight='bold',fontsize=19)
    fig.legend(handles=[Patch(color=PALETTE[k],label=ZH[k]) for k in ('rotor','stator','outlet')],loc='upper right',
               bbox_to_anchor=(.98,.982),frameon=False,ncols=3,fontsize=11,handlelength=1.1)
    fig.text(.05,.903,'横轴 X，纵轴 Y，单位 mm。上排穿过静子流道，下排穿过上一版转静接口尺寸比最大的重叠片。两列同位置、同比例。',fontsize=10,color='#425b71')
    for col,(root,tag,g) in enumerate(zip([old,new],['上一版','本轮'],growth)):
        val=g['interfaces']['-19'];ax,bx=axs[:,col];frame(ax,(16,41,-28,-16.2));frame(bx,(x-1.9,x+1.9,-19.9,-18.1))
        ax.set_title(f'{tag}   /   Z = 0.317 mm       转静接口尺寸比 P95 = {val["p95"]:.3f}',loc='left',fontsize=11,pad=7,weight='bold')
        bx.set_title(f'{tag}   /   Z = {z:.3f} mm       标记 X = {x:.3f}，Y = −19 mm',loc='left',fontsize=11,pad=7,weight='bold')
        with h5py.File(root/'fan8025.cgns') as f:
            for key in ['rotor','stator','outlet']:
                group=f['base/fluid_'+key];p=xyz(group)
                for name,kind,lo,hi,offsets,idx in sections(group):
                    if kind!=22:continue
                    for k in range(0,len(offsets)-1,50000):
                        stop=min(k+50000,len(offsets)-1);off=offsets[k:stop+1];conn=idx[off[0]:off[-1]]-1
                        for dest,plane in [(ax,.317),(bx,z)]:
                            if dest==bx and key=='outlet':continue
                            lines=cuts(p,off-off[0],conn,plane);l,r=dest.get_xlim();b,t=dest.get_ylim()
                            keep=(lines[:,:,0].max(1)>=l)&(lines[:,:,0].min(1)<=r)&(lines[:,:,1].max(1)>=b)&(lines[:,:,1].min(1)<=t)
                            if keep.any():dest.add_collection(LineCollection(lines[keep],colors=PALETTE[key],linewidths=(.85 if dest==bx else .48) if name=='InternalFaces' else 1.1))
        bx.scatter(x,-19,facecolors='none',edgecolors='#cf2247',s=130,lw=1.7,zorder=8)
    fig.text(.05,.023,'尺寸比取相邻单元体积比的立方根，P95 按两侧真实重叠面积加权。红圈定位旧版最差点，不代表新版极值位置。',fontsize=9.5,color='#48647b')
    fig.savefig(out/'interfaces.png');plt.close(fig)

if __name__=='__main__':draw(*map(Path,sys.argv[1:4]))
