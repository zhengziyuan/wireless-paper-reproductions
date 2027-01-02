"""Draw only freshly computed numerical rows. No artwork or stored score inputs."""
import math
from html import escape

INK='#112F45'
GRAY='#435E73'
LIGHT='#D6E1E6'
DARK='#164464'
GREEN='#006F63'
GOLD='#A64622'
BLUE='#2156A1'
WHITE='#FFFFFF'
DESIGNS={'AP':GREEN,'MR-S':GOLD,'MR-TTS':BLUE}


def chart(data,figure):
    group=[r for r in data if int(r['figure'])==figure]
    series={k:sorted((r for r in group if r['method']==k),key=lambda r:float(r['cap'])) for k in DESIGNS}
    xs=[i/100 for i in range(1,13)]
    if any([float(r['cap']) for r in g]!=xs for g in series.values()):
        raise ValueError('expected the 12 measured settings for each method')
    values={k:[float(r['follow_up']) for r in v] for k,v in series.items()}
    diff=[a-b for a,b in zip(values['MR-S'],values['MR-TTS'],strict=True)]
    cap=14 if figure==4 else 4
    low,hi=(-.02,.12) if figure==4 else (-1.0,0.)
    if not (min(diff)>=low and max(diff)<=hi and all(0<=min(v)<=max(v)<=cap for v in values.values())):
        raise ValueError('points outside figure range')
    w,h=1120,818
    parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img" font-family="Segoe UI, Microsoft YaHei, PingFang SC, sans-serif">',
           f'<title>图 {figure} · 六位用户中的最低信干噪比</title>',
           '<desc>上图是三种发射方式的数值解，下图表示两种匹配方式的差。每颗卫星平均功率上限 50 W。</desc>']

    def label(x,y,s,sz=16,t=INK,anchor='start',weight=400):
        parts.append(f'<text x="{x:.4f}" y="{y:.4f}" font-size="{sz}" font-weight="{weight}" fill="{t}" text-anchor="{anchor}">{escape(str(s))}</text>')

    def box(x,y,dx,dy,t):
        parts.append(f'<rect x="{x}" y="{y}" width="{dx}" height="{dy}" fill="{t}"/>')

    def line(x1,y1,x2,y2,color=LIGHT,sw=1):
        parts.append(f'<line x1="{x1:.5f}" y1="{y1:.5f}" x2="{x2:.5f}" y2="{y2:.5f}" stroke="{color}" stroke-width="{sw}"/>')

    def point(x,y,k):
        if k=='MR-S':
            parts.append(f'<rect x="{x-5.5:.5f}" y="{y-5.5:.5f}" width="11" height="11" fill="{WHITE}" stroke="{GOLD}" stroke-width="2.5"/>')
        elif k=='MR-TTS':
            parts.append(f'<circle cx="{x:.5f}" cy="{y:.5f}" r="3.65" fill="{BLUE}"/>')
        else:
            t=GREEN if k=='AP' else DARK
            parts.append(f'<circle cx="{x:.5f}" cy="{y:.5f}" r="5" fill="{t}" stroke="{WHITE}" stroke-width="1.5"/>')

    def path(name,pts,color):
        positions=' '.join(f'{x:.5f},{y:.5f}' for x,y in pts)
        parts.append(f'<polyline id="{name}" points="{positions}" fill="none" stroke="{color}" stroke-width="2.7" stroke-linejoin="round"/>')
        for x,y in pts:
            point(x,y,name)

    box(0,0,w,h,WHITE)
    box(0,0,w,7,DARK)
    label(43,55,f'图 {figure}   /   六位用户中最低的信干噪比',30,INK,weight=700)
    label(43,92,'三颗卫星，每颗平均功率上限 50 W。横轴是受保护站允许的干扰与噪声之比。',17,GRAY)
    label(1079,54,'多星多 RIS   /   补充计算',16,DARK,'end',700)
    label(1079,92,'低轨链路莱斯因子  '+('20' if figure==4 else '0')+' dB',16,GRAY,'end')
    line(42,119,1079,119)
    x=lambda i:88+59*i
    y=lambda v:476-v*284/cap
    b=lambda v:702-(v-low)*120/(hi-low)
    label(43,158,'最低 SINR · 线性值越大越好',17,INK,weight=700)
    for i,k in enumerate(DESIGNS):
        xp=(373,483,618)[i]
        line(xp,152,xp+36,152,DESIGNS[k],2.7)
        point(xp+18,152,k)
        label(xp+47,158,k,16,DESIGNS[k],weight=700)
    for i in range(12):
        line(x(i),192,x(i),476,'#ECF1F3')
        line(x(i),582,x(i),702,'#ECF1F3')
        label(x(i),505,f'{xs[i]:.2f}',14,GRAY,'middle')
        label(x(i),731,f'{xs[i]:.2f}',14,GRAY,'middle')
    for v in range(0,cap+1,2 if cap>4 else 1):
        line(x(0),y(v),x(11),y(v))
        label(71,y(v)+5,str(v),15,GRAY,'end')
    for k,vs in values.items():
        path(k,[(x(i),y(v)) for i,v in enumerate(vs)],DESIGNS[k])
    label(43,554,'两种匹配方式相差多少？',17,INK,weight=700)
    label(737,554,'MR-S 减 MR-TTS，正值表示 MR-S 更高',15,GRAY,'end')
    for v in ((-.02,0,.04,.08,.12) if figure==4 else (-1.,-.75,-.50,-.25,0)):
        line(x(0),b(v),x(11),b(v),GRAY if v==0 else LIGHT,1.5 if v==0 else 1)
        label(71,b(v)+5,'0' if v==0 else f'{v:.2f}'.replace('-','−'),14,GRAY,'end')
    path('difference',[(x(i),b(v)) for i,v in enumerate(diff)],DARK)
    label(412,770,'干扰限额 / 噪声功率',16,INK,'middle',600)

    box(775,141,304,593,'#F1F6F8')
    label(799,184,'角度检查通过数',20,DARK,weight=700)
    label(799,221,'发射方式',15,GRAY)
    label(970,221,'Refined',15,GRAY,'end')
    label(1056,221,'补充后',15,GRAY,'end')
    line(799,235,1056,235)
    for i,(k,v) in enumerate(series.items()):
        top=268+i*42
        label(799,top,k,17,DESIGNS[k],weight=700)
        for pos,field in [(970,'angle_pass'),(1056,'follow_pass')]:
            n=sum(int(r[field]) for r in v)
            label(pos,top,f'{n} / 12',16,INK if field=='angle_pass' else GREEN,'end',600)
    line(799,374,1056,374)
    label(799,411,'两版的数值接近吗？',18,INK,weight=700)
    maximum=max(abs(float(r['change'])) for r in group)
    label(799,447,'最低 SINR 最大绝对变化',15,GRAY)
    label(799,488,f'{maximum:.3e}',26,DARK,weight=700)
    label(799,527,'上图只画补充后的结果。',15,GRAY)
    label(799,555,'两版的差别小于线条宽度。',15,GRAY)
    line(799,580,1056,580)
    label(799,616,'发射方向如何确定？',18,INK,weight=700)
    for i,(k,s) in enumerate([('AP','自由优化波束'),('MR-S','跟随平均信道'),('MR-TTS','跟随当前信道')]):
        label(799,650+i*30,k,15,DESIGNS[k],weight=700)
        label(895,650+i*30,s,15,INK)
    line(42,786,1079,786)
    label(43,808,'每个点都重新计算了相位和发射方案。连线只用于阅读。',13,GRAY)
    label(1079,808,'通过角度检查不能保证全局最优。',13,GRAY,'end')
    parts.append('</svg>')
    return '\n'.join(parts)+'\n'


def save(out,rows):
    for f in sorted({int(r['figure']) for r in rows}):
        svg=chart(rows,f)
        with (out/f'figure-{f}.svg').open('x',encoding='utf8',newline='') as fp:
            fp.write(svg)
