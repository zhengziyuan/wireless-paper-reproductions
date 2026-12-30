"""Show the article's full horizontal range with gaps beyond the verified inputs."""
from pathlib import Path
import sys
if __name__=='__main__':
    sys.path[:0]=[str(Path(__file__).resolve().parent.parent),str(Path(__file__).resolve().parent.parent/'models')]
from charts import Chart, INK, GRAY, ORANGE, TEAL, BLUE
from report_six import MODES, rates, read, HERE


def draw(q,vectors):
    d=q['D']
    refs=rates(vectors,20)
    c=Chart('Figure 20 / Grid search with six antennas',
            'Five users. Grid size D per axis. Sum rates in bit/s/Hz after statistical selection, 100 geometries per verified D.',741)
    c.legend(38,109,INK,'Paper grid')
    c.legend(202,109,TEAL,'Python')
    c.legend(336,109,ORANGE,'MATLAB','6 3')
    c.legend(486,109,GRAY,'Paper SCA','2 3')
    c.legend(653,109,BLUE,'Continuous design, both languages','8 5')
    for i,key in enumerate(MODES):
        left=68+515*i
        axis=list(range(8,25,4))if key=='MRT'else list(range(16,41,6))
        X,Y=c.axes(left,171,436,207,list(range(3,13)),axis,key+' / Mean per grid size')
        published=[(X(k),Y(y))for k,y in enumerate(refs[key+'_enumeration'],3)]
        c.line(published,INK)
        for x,y in published:c.dot(x,y,INK,3.5)
        base=q['python']['movement'][key]
        for value,color,style in [(base['reference'],GRAY,'2 3'),(base['mean'],BLUE,'8 5')]:
            c.line([(X(3),Y(value)),(X(12),Y(value))],color,2,style)
        for tag,color,style,w in [('python',TEAL,'',4),('matlab',ORANGE,'6 3',2.2)]:
            table=q[tag]['grid'][key]
            p=[(X(x),Y(y['mean']))for x,y in zip(d,table,strict=True)]
            if len(p)>1:c.line(p,color,w,style)
            for x,y in p:c.dot(x,y,color,w+1)
        line=q['paired'][key]
        c.label(left,446,'Identical selected sets out of 100',16,weight=650)
        for j,(g,count)in enumerate(zip(d,line['same_by_grid'],strict=True)):
            y=478+j*32
            c.label(left,y+4,'D = '+str(g),14)
            c.line([(left+70,y),(left+370,y)],'#D9E2EB',10)
            c.line([(left+70,y),(left+70+3*count,y)],TEAL,10)
            c.label(left+417,y+5,str(count),15,INK,'end',650)
        c.label(left,627,'Largest difference in a paired draw',14,GRAY)
        c.label(left,653,f"Same set   {line['max_when_same']:.2e}        All sets   {line['max_gap']:.4f}",15,INK,weight=600)
    c.line([(36,682),(1044,682)],'#D9E2EB',1)
    c.label(37,711,'Only colored grid markers have both independently ranked arrays. A horizontal line uses one continuous design per geometry.',14,GRAY)
    return c.finish()


if __name__=='__main__':
    data=draw(read(HERE/'summary.json'),read(HERE.parent/'models/vectors.json'))
    assert data==(HERE/'comparison.svg').read_text('utf8')
