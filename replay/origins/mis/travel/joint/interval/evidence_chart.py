"""Visual summary of counts. Coordinates use no old drawing or chart samples."""
from html import escape

PAPER = '#F8F8F5'
INK = '#112C41'
QUIET = '#3F5A6B'
COLORS = ('#007566','#4277AB','#A2ABBB','#E9AB4A')
CATEGORIES = ('separated','weaker_command','equal_optima','open')
LABELS = ('Proven gain','Below static','Exact tie','Undecided')


def render(data):
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1180" height="996" viewBox="0 0 1180 996" role="img" aria-labelledby="title desc">',
        '<title id="title">When does a moving surface beat every stationary design?</title>',
        '<desc id="desc">Counts of certified gains, supplied commands below feasible stationary service, exact ties and unresolved comparisons. Budgets include the return trip.</desc>',
        '<rect width="1180" height="996" fill="'+PAPER+'"/>',
        '<g font-family="DejaVu Sans,Arial,sans-serif">']
    def word(x,y,s,size=14,ink=INK,anchor='start',weight=400):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
                   f'font-weight="{weight}" fill="{ink}">{escape(str(s))}</text>')
    def rect(x,y,w,h,ink):
        out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{ink}"/>')

    word(36,42,'When does a moving surface beat every stationary design?',28,weight=700)
    word(36,73,'Worst-user linear SNR   /   Counts by original figure and travel allowance   /   One phase pair per design',16,QUIET)
    for i,(label,ink) in enumerate(zip(LABELS,COLORS,strict=True)):
        x = 742+116*i
        rect(x-42,94,16,10,ink)
        word(x-34,126,label,13,anchor='middle',weight=600)
    word(36,126,'Design',14,weight=600)
    word(182,126,'Share of entries within each row',14,weight=600)
    modes = ('free','locked_1','joint_1','locked_2','joint_2','locked_4','joint_4')
    names = ('Free travel','Fixed     ×1','Joint     ×1','Fixed     ×2','Joint     ×2','Fixed     ×4','Joint     ×4')
    index = {(v['figure'],v['mode']):v for v in data}
    if len(data)!=len(index) or len(data)!=21:
        raise ValueError('expected a complete 3 by 7 count table')
    for i,(fig,sub) in enumerate(((9,'Same first-layer rectangle'),(10,'Equal total cell count'),
                                   (11,'Same first-layer rectangle'))):
        top = 145+243*i
        rect(27,top,1126,27,'#E5EBEB')
        entries = index[fig,'free']['entries']
        word(37,top+19,f'Fig. {fig}    /    {sub}    /    {entries} settings',15,weight=600)
        for j,(mode,name) in enumerate(zip(modes,names,strict=True)):
            row = index[fig,mode]
            y = top+49+27*j
            word(37,y,name,14,weight=600 if mode.startswith('joint') else 400)
            start = 0
            for h,(key,ink) in enumerate(zip(CATEGORIES,COLORS,strict=True)):
                start += row[key]
                if row[key]:
                    # No minimum segment width. Decimal scaling preserves rare cases.
                    def at(n):
                        return f'{n//1000}.{n%1000:03d}'
                    end = start*448000//entries
                    begin = (start-row[key])*448000//entries
                    rect(at(182000+begin),y-12,at(end-begin),13,ink)
                word(708+116*h,y,row[key],15,anchor='middle',weight=600 if not h else 400)
            if start!=entries or row['entries']!=entries:
                raise ValueError('inconsistent panel counts')
    rect(36,878,1108,1,'#9DABB5')
    word(36,907,'Fixed keeps the original phases. Joint also redesigns phases. One trip goes from the home corner to its opposite and back.',14,QUIET)
    word(36,934,'Proven gain exceeds a stationary upper bound. Below static applies only to this command, even if its route is reselected.',14,QUIET)
    word(36,961,'Both use a 0.000001 SNR margin. Exact tie compares the optima. Undecided means the enclosures do not separate.',14,QUIET)
    out.append('</g></svg>')
    return '\n'.join(out)+'\n'
