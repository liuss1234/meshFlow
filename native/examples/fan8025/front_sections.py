"""Two registered, absolute-plane sections of the actual pre-assembly volume meshes."""
from pathlib import Path
import argparse
import matplotlib
matplotlib.use('Agg')
from sections import section,paint,base,B,R,aqua,amber,ink,teal,muted,Rectangle,plt


def run():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('before','after','output'):ap.add_argument(k,type=Path)
    ap.add_argument('--label',default='front02c')
    a=ap.parse_args()
    fig=base('8025  /  叶尖棱线与第一排核心','同位置对照     ·     两版均关闭可选修复     ·     按实际网格面求交，未进行显示平滑')
    for i,(zone,name) in enumerate([(a.before,'ports01'),(a.after,a.label)]):
        left=.033+i*.48
        for j,(plane,x,z,width,h,scale,label) in enumerate([
                (-15.60,-13.42,-33.40,3.75,1.57,.5,'主面与叶尖端面交线'),
                (-10.50,2.35,36.87,7.5,3.14,1.,'叶尖与机壳间隙')]):
            top=.833-.392*j
            fig.text(left,top,name+'   /   '+label,fontproperties=B,size=12,color=ink)
            fig.text(left+.448,top,f'Y = {plane:.2f} mm',ha='right',fontproperties=R,size=10,color=teal)
            data=section(zone,plane,True)
            paint(fig,[left,top-.346,.454,.327],data,x,z,width,h,scale,.42,True)
            del data
    for i,(col,name) in enumerate([(aqua,'棱柱层'),(amber,'收口'),('#a6c8df','多面体核心'),('#a795e7','接完整柱顶的核心')]):
        x=.038+i*.125
        fig.add_artist(Rectangle((x,.036),.014,.014,fc=col,transform=fig.transFigure))
        fig.text(x+.019,.036,name,fontproperties=R,color=ink,size=10)
    fig.text(.959,.036,'几何剖切  /  非流场模拟',ha='right',fontproperties=R,color=muted,size=10)
    fig.savefig(a.output);plt.close(fig)


if __name__=='__main__':run()
