"""Dependency-free SVG figures from matched synthetic cases."""
from collections import defaultdict
from html import escape
import math
from statistics import median

RATES = [0,10,50,100,200,500,1000,1500,2000,3000]
LENGTHS = [16,32,64,128,256,512,1000,2000,5000,10000,20000,50000]
INK, MUTED, RULE = '#172f40','#4e6474','#dce4e9'
TEAL, RED, BLUE, GOLD = '#006e69','#b14324','#4e50a0','#986400'


class Figure:
    def __init__(self, h, title, caption):
        self.v = [f'<svg xmlns="http://www.w3.org/2000/svg" width="990" height="{h}" viewBox="0 0 990 {h}">',
                  f'<title>{escape(title)}</title>', '<rect width="100%" height="100%" fill="#fff"/>',
                  '<g font-family="Helvetica,Arial,sans-serif" font-size="13">']
        self.text(28,36,title,22,align='start',bold=True)
        self.text(28,61,caption,14,align='start',color=MUTED)

    def text(self,x,y,value,size=13,align='middle',color=INK,bold=False):
        self.v.append(f'<text x="{x:.1f}" y="{y:.1f}" fill="{color}" font-size="{size}" '
                      f'font-weight="{700 if bold else 400}" text-anchor="{align}">{escape(str(value))}</text>')

    def line(self,x1,y1,x2,y2,c=RULE,width=1):
        self.v.append(f'<path d="M{x1:.1f},{y1:.1f} L{x2:.1f},{y2:.1f}" stroke="{c}" stroke-width="{width}"/>')

    def save(self,path):
        path.write_text('\n'.join(self.v+['</g></svg>'])+'\n')


def ratio(rows):
    if len(rows)!=2 or not all(r['speedup'] for r in rows):
        return None
    return sum(r['ksw_ns'] for r in rows)/sum(r['bf_ns'] for r in rows)


def heatmap(out,grid,title,panels,path):
    fig = Figure(112+len(panels)*421,title,
        'KSW2 ns / Bitfront ns, summed across two seeds. Above 1× (teal), Bitfront took less time. Below 1× (rust), KSW2 took less time.')
    for k,(model,task,engine,band,subtitle) in enumerate(panels):
        top = 94+k*421
        fig.text(28,top,subtitle,16,align='start',bold=True)
        fig.text(90,top+26,'bp / edits',align='end',color=MUTED)
        for j,rate in enumerate(RATES):
            fig.text(141+86*j,top+26,f'{rate/100:g}%',bold=True)
        for i,n in enumerate(LENGTHS):
            y = top+35+30*i
            fig.text(89,y+19,f'{n:,}',align='end',bold=True)
            for j,rate in enumerate(RATES):
                x = 99+j*86
                rows = grid[model,task,engine,band,n,rate]
                r = ratio(rows)
                if r is None:
                    fill,fg,label = '#f2f5f6', MUTED, '×' if rows else '–'
                else:
                    intensity=min(1,abs(math.log2(r))/4)**.6
                    base = (0,102,99) if r>=1 else (169,57,29)
                    rgb = tuple(round(244+(c-244)*intensity) for c in base)
                    fill = '#%02x%02x%02x'%rgb
                    fg = '#ffffff' if intensity>.64 else INK
                    label = f'{r:.2f}' if r<10 else f'{r:.1f}' if r<100 else f'{r:.0f}'
                fig.v.append(f'<rect x="{x}" y="{y}" width="84" height="28" rx="3" fill="{fill}"/>')
                fig.text(x+42,y+19,label,color=fg)
    fig.text(28,93+len(panels)*421,'– resource limit or not run     × at least one non-optimal or incomplete result     Rates count planted edits, rounded up to ≥1 if positive.',align='start',color=MUTED)
    fig.save(out/path)


def curves(out,grid,lengths,memory=False):
    if memory:
        lines = [('bf_peak','Bitfront',TEAL),('ksw_peak','KSW2 · kalloc',RED),
                 ('ksw_noarena_peak','KSW2 · no arena',GOLD),('wfa_peak','WFA2',BLUE)]
        title,caption,file = ('Peak live heap at 1% planted edits',
            'Two-piece global traceback, unbanded. Median of the two per-pair peaks; includes warmed retained capacity.', 'memory.svg')
    else:
        lines = [(r,f'{r/100:g}%',c) for r,c in zip((100,500,1000,2000),(TEAL,BLUE,GOLD,RED))]
        title,caption,file = ('Gap-fill runtime by sequence length and edit rate',
            'Two-piece traceback · KSW2 first pass (w = 30,001) / Bitfront. Above 1×, Bitfront took less time.', 'speedup.svg')
    fig = Figure(480,title,caption)
    points = []
    for j,(key,name,color) in enumerate(lines):
        x = 100+216*j
        fig.line(x,94,x+24,94,color,3)
        fig.text(x+32,99,name,14,align='start',color=color,bold=True)
        ys = []
        for n in lengths:
            if memory:
                data = grid['dual','path','ksw',-1,n,100]
                value = median(r[key] for r in data) if data else None
            else:
                value = ratio(grid['dual','path','mapper',30001,n,key])
            ys.append(math.log2(value) if value else None)
        points.append((ys,color))
    values = [v for ys,c in points for v in ys if v is not None]
    if not values:
        return
    step = 3 if memory else 2
    low = math.floor(min(values)/step)*step
    high = max(low+step,math.ceil(max(values)/step)*step)
    def y(v): return 405-274*(v-low)/(high-low)
    def x(i): return 112+831*i/max(1,len(lengths)-1)
    for tick in range(low,high+1,step):
        fig.line(102,y(tick),955,y(tick),MUTED if tick==0 else RULE,2 if tick==0 else 1)
        size = 2**tick
        if memory:
            value = f'{size/1048576:g} MiB' if size>=1048576 else f'{size/1024:g} KiB' if size>=1024 else f'{size} B'
        else:
            value = f'{size:.3g}×'
        fig.text(91,y(tick)+4,value,align='end',color=MUTED)
    for i,n in enumerate(lengths): fig.text(x(i),431,f'{n:,}',color=MUTED)
    fig.text(528,461,'Template length (bp)  ·  categorical spacing',14)
    for ys,color in points:
        for i,v in enumerate(ys):
            if v is None: continue
            if i and ys[i-1] is not None: fig.line(x(i-1),y(ys[i-1]),x(i),y(v),color,2.5)
            fig.v.append(f'<circle cx="{x(i):.1f}" cy="{y(v):.1f}" r="4" fill="{color}"/>')
    fig.save(out/file)


def figures(out,rows):
    grid = defaultdict(list)
    for r in rows:
        if r['bin']=='grid':
            grid[r['model'],r['task'],r['engine'],r['band'],int(r['length']),int(r['rate_bp'])].append(r)
    lengths = sorted({key[4] for key in grid if key[2]=='ksw'})
    heatmap(out,grid,'Exact, unbanded global alignment',
        [(m,t,'ksw',-1,('One piece' if m=='affine' else 'Two pieces')+' · '+('score only' if t=='score' else 'traceback'))
         for m in ['affine','dual'] for t in ['score','path']], 'exact.svg')
    heatmap(out,grid,'Mapper-style global traceback',
        [('dual','path','mapper',w,f'Two pieces · APPROX_MAX · w = {w:,}'+(' (long-read preset)' if w==30001 else ''))
         for w in [30001,128,32]], 'mapper.svg')
    curves(out,grid,lengths)
    curves(out,grid,lengths,True)
