"""
ABD Teoremi ile Harita Üzerinde Rota Çizimi
"""
import pygame, requests, math, os, io, threading, time, string
pygame.init()

SW, SH   = 1400, 900
PANEL_W  = SW // 5
MAP_W    = SW - PANEL_W
MAP_H    = SH
TS       = 256

WHITE      = (255, 255, 255)
PANEL_BG   = ( 20,  25,  38)
PANEL_TXT  = (225, 225, 225)
PANEL_DIM  = (140, 145, 165)
PANEL_LINE = ( 55,  65,  90)
PANEL_INP  = ( 32,  40,  58)
BLUE       = ( 80, 145, 255)
RED_BR     = (255,  38,  38)
YELLOW     = (220, 220,  80)

TRI_ECOLS = [
    [(230,60,60),(60,210,60),(70,110,245)],
    [(245,155,20),(160,55,235),(20,205,205)],
    [(215,20,145),(20,180,85),(185,125,20)],
]
ABD_COLS = [
    (235, 75, 75),(65,210, 75),(75,110,245),(245,155, 20),
    (165, 60,240),(20,210,210),(225, 65,165),(145,235, 20),(175,105, 30),
]
VCOLS  = [(235,45,45),(45,190,45),(45,65,235)]
ALPHA  = string.ascii_uppercase
R_EARTH = 6_371_000.0

# Coğrafi dönüşüm 
def ll_to_enu(la, lo, la0, lo0):
    x = R_EARTH * math.radians(lo - lo0) * math.cos(math.radians(la0))
    y = R_EARTH * math.radians(la - la0)
    return x, y

def enu_to_ll(x, y, la0, lo0):
    la = la0 + math.degrees(y / R_EARTH)
    lo = lo0 + math.degrees(x / (R_EARTH * math.cos(math.radians(la0))))
    return la, lo

def haversine(la1, lo1, la2, lo2):
    d1 = math.radians(la2 - la1)
    d2 = math.radians(lo2 - lo1)
    a  = (math.sin(d1/2)**2
          + math.cos(math.radians(la1))
          * math.cos(math.radians(la2))
          * math.sin(d2/2)**2)
    return 2 * R_EARTH * math.asin(math.sqrt(max(0.0, min(1.0, a))))

def fmt_m(m):
    return f"{m/1000:.3f} km" if m >= 1000 else f"{m:.1f} m"
def fmt_m2(m2):
    return f"{m2/1e6:.4f} km²" if m2 >= 1e6 else f"{m2:.1f} m²"

# Geometri
def dist(a, b): return math.hypot(a[0]-b[0], a[1]-b[1])
def along(a, b, t): return (a[0]+t*(b[0]-a[0]), a[1]+t*(b[1]-a[1]))

def abd_one_vertex(V, P, Q):
    """
    PDF İspat (Denklem 5-7):
      a = |PQ|  (V'nin karşı kenarı)
      b = |VQ|  (VQ kenarı)
      c = |VP|  (VP kenarı)
      s = a+b+c
      Δ = s² − 8bc
      Kök 1: x₁ = (s+√Δ)/4,  y₁ = s/2 − x₁  (Grup 2 ve 3)
      Kök 2: x₂ = (s−√Δ)/4,  y₂ = s/2 − x₂  (yalnızca Grup 3: a < c)
      Geçerlilik: 0 < x < c  VE  0 < y < b
    Her iki kök BAĞIMSIZ olarak kontrol edilir ve geçerliyse eklenir.
    """
    a = dist(P, Q)
    b = dist(V, Q)
    c = dist(V, P)
    if min(a, b, c) < 1e-9:
        return []
    s = a + b + c
    D = s * s - 8.0 * b * c
    if D < 0:
        return []
    sq  = math.sqrt(max(0.0, D))
    out = []
    for sgn in (+1, -1):
        x = (s + sgn * sq) / 4.0
        y = s / 2.0 - x
        if x <= 1e-9 or y <= 1e-9: continue
        if x >= c        or y >= b: continue
        out.append((along(V, P, x / c), along(V, Q, y / b), x, y))
    return out

def compute_all_abds(lls):
    if len(lls) < 3:
        return [], []
    la0, lo0 = lls[0]
    enu = [ll_to_enu(la, lo, la0, lo0) for la, lo in lls]
    A, B, C = enu

    # (V, P, Q, e_k1, e_k2, vertex_index, vertex_name)
    configs = [
        (A, B, C, 0, 2, 0, 'A'),
        (B, A, C, 0, 1, 1, 'B'),
        (C, A, B, 2, 1, 2, 'C'),
    ]

    result     = []
    vertex_rep = []

    for V, P, Q, ei1, ei2, vi, vname in configs:
        a_m = dist(P, Q); b_m = dist(V, Q); c_m = dist(V, P)
        s_m = a_m + b_m + c_m
        D   = s_m * s_m - 8.0 * b_m * c_m

        found_count = 0
        for k1_e, k2_e, x, y in abd_one_vertex(V, P, Q):
            k1_ll = enu_to_ll(k1_e[0], k1_e[1], la0, lo0)
            k2_ll = enu_to_ll(k2_e[0], k2_e[1], la0, lo0)
            result.append(dict(
                k1_ll=k1_ll, k2_ll=k2_ll,
                vi=vi, x=x, y=y,
                e1_idx=ei1, e2_idx=ei2
            ))
            found_count += 1

        vertex_rep.append((vname, D, a_m, b_m, c_m, found_count))

    return result, vertex_rep

# Alan ve çevre
def poly_area_enu(pts_ll, la0, lo0):
    enu = [ll_to_enu(la, lo, la0, lo0) for la, lo in pts_ll]
    n = len(enu); s = 0
    for i in range(n):
        j = (i+1) % n
        s += enu[i][0]*enu[j][1] - enu[j][0]*enu[i][1]
    return abs(s) / 2

def poly_perim_ll(pts_ll):
    n = len(pts_ll)
    return sum(haversine(*pts_ll[i], *pts_ll[(i+1)%n]) for i in range(n))

def partition_geo(tri_ll, k1_ll, k2_ll, e1_idx, e2_idx, V_screen, k1_s, k2_s):
    la0, lo0 = tri_ll[0]
    combo_ll = list(tri_ll)
    combo_s  = list(V_screen)

    inserts = sorted(
        [(e1_idx, k1_ll, k1_s), (e2_idx, k2_ll, k2_s)],
        key=lambda r: r[0], reverse=True
    )
    for slot, pll, ps in inserts:
        combo_ll.insert(slot + 1, pll)
        combo_s.insert(slot + 1, ps)

    def find_idx(target):
        for idx, v in enumerate(combo_ll):
            if abs(v[0]-target[0]) < 1e-9 and abs(v[1]-target[1]) < 1e-9:
                return idx
        return 0

    i1 = find_idx(k1_ll); i2 = find_idx(k2_ll)
    if i1 == i2:
        ta  = poly_area_enu(tri_ll, la0, lo0)
        tp  = poly_perim_ll(tri_ll)
        ctr = tuple(sum(V_screen[j][k] for j in range(3))/3 for k in range(2))
        return ta/2, tp/2, ta/2, tp/2, ctr, ctr

    n = len(combo_ll)

    def trace(start, end):
        pll=[]; ps=[]; idx=start
        while True:
            pll.append(combo_ll[idx]); ps.append(combo_s[idx])
            if idx == end: break
            idx = (idx+1) % n
        return pll, ps

    p1_ll, p1_s = trace(i1, i2)
    p2_ll, p2_s = trace(i2, i1)
    ctr = lambda pts: (sum(p[0] for p in pts)/len(pts), sum(p[1] for p in pts)/len(pts))
    return (poly_area_enu(p1_ll, la0, lo0), poly_perim_ll(p1_ll),
            poly_area_enu(p2_ll, la0, lo0), poly_perim_ll(p2_ll),
            ctr(p1_s), ctr(p2_s))

def seg_pt_dist(p, a, b):
    dx,dy = b[0]-a[0], b[1]-a[1]
    if dx==dy==0: return dist(p, a)
    t = max(0, min(1, ((p[0]-a[0])*dx+(p[1]-a[1])*dy)/(dx*dx+dy*dy)))
    return dist(p, (a[0]+t*dx, a[1]+t*dy))

def validate_ll(la, lo):
    if not (-90<=la<=90):   raise ValueError(f"Enlem {la:.4f} geçersiz")
    if not (-180<=lo<=180): raise ValueError(f"Boylam {lo:.4f} geçersiz")

# Tile
CACHE_DIR = os.path.join(os.path.expanduser('~'), '.abd_tiles')
os.makedirs(CACHE_DIR, exist_ok=True)
_tcache={}; _tload=set(); _tlock=threading.Lock()

def _fetch(z, tx, ty):
    path = os.path.join(CACHE_DIR, f'{z}_{tx}_{ty}.png')
    if os.path.exists(path):
        try:
            s = pygame.image.load(path)
            with _tlock: _tcache[(z,tx,ty)] = s
        except: pass
        return
    try:
        r = requests.get(f'https://tile.openstreetmap.org/{z}/{tx}/{ty}.png',
                         headers={'User-Agent':'ABDHarita/8.0'}, timeout=10)
        if r.status_code == 200:
            open(path,'wb').write(r.content)
            s = pygame.image.load(io.BytesIO(r.content))
            with _tlock: _tcache[(z,tx,ty)] = s
    except: pass
    finally:
        with _tlock: _tload.discard((z,tx,ty))

def req_tile(z, tx, ty):
    k = (z,tx,ty)
    with _tlock:
        if k in _tcache or k in _tload: return
        _tload.add(k)
    threading.Thread(target=_fetch, args=(z,tx,ty), daemon=True).start()

# Harf havuzları
class VtxPool:
    def __init__(self): self._used = set()
    def take(self, n=1):
        res = []
        for ch in ALPHA:
            if ch not in self._used:
                self._used.add(ch); res.append(ch)
                if len(res) == n: break
        return res
    def release(self, letters):
        for l in letters: self._used.discard(l)
    def peek_next(self, offset=0):
        cnt = 0
        for ch in ALPHA:
            if ch not in self._used:
                if cnt == offset: return ch
                cnt += 1
        return '?'

class ABDPool:
    def __init__(self): self._used = set(); self._ki = 1
    def take(self):
        for ch in string.ascii_lowercase:
            if ch not in self._used:
                self._used.add(ch)
                k1 = f'k{self._ki}'; k2 = f'k{self._ki+1}'; self._ki += 2
                return ch, k1, k2
        return '?','k?','k?'
    def release(self, labels):
        for l in labels: self._used.discard(l)

def make_fonts():
    try:
        return dict(
            title=pygame.font.SysFont('Arial',15,bold=True),
            bold =pygame.font.SysFont('Arial',15,bold=True),
            med  =pygame.font.SysFont('Arial',14),
            sm   =pygame.font.SysFont('Arial',12),
            lg   =pygame.font.SysFont('Arial',18),
            ml   =pygame.font.SysFont('Arial',13,bold=True),
        )
    except:
        f = pygame.font.Font(None,18)
        return {k:f for k in ('title','bold','med','sm','lg','ml')}

# Ana sınıf
class App:
    def __init__(self):
        self.screen = pygame.display.set_mode((SW,SH))
        pygame.display.set_caption('ABD Teoremi ile Rota Belirlenmesi')
        self.clock  = pygame.time.Clock()
        self.F      = make_fonts()
        self.vpool  = VtxPool()
        self.apool  = ABDPool()

        self.zoom=10; self.offx=0.0; self.offy=0.0
        self.clat=41.0; self.clon=29.0; self._c2o()
        self.drag=False; self.dstart=None; self.doffs=None
        self.mlat=0.0; self.mlon=0.0
        self.cx=None; self.cy=None
        self.held=set()

        self.tris=[]; self.placing=[]
        self.sel=None; self.locked=set()
        self.show_lbl=True; self.extmap={}

        self.inx=''; self.iny=''; self.afld=None
        self._rxr=pygame.Rect(0,0,0,0); self._ryr=pygame.Rect(0,0,0,0)
        self._hbr=pygame.Rect(0,0,0,0)
        self._zir=pygame.Rect(0,0,0,0); self._zor=pygame.Rect(0,0,0,0)
        self.show_help=False; self.notif=''; self.ntime=0
        self._req_tiles()

    # Koordinat 
    def _c2o(self):
        n=2**self.zoom
        self.offx=(self.clon+180)/360*n*TS-MAP_W/2
        lr=math.radians(self.clat)
        self.offy=(1-math.log(math.tan(lr)+1/math.cos(lr))/math.pi)/2*n*TS-MAP_H/2

    def ll2s(self, la, lo):
        n=2**self.zoom
        px=(lo+180)/360*n*TS-self.offx
        lr=math.radians(la)
        py=(1-math.log(math.tan(lr)+1/math.cos(lr))/math.pi)/2*n*TS-self.offy
        return px, py

    def s2ll(self, px, py):
        n=2**self.zoom
        lo=(px+self.offx)/(n*TS)*360-180
        my=math.pi*(1-2*(py+self.offy)/(n*TS))
        la=math.degrees(math.atan(math.sinh(my)))
        return la, lo

    def _req_tiles(self):
        n=2**self.zoom
        x0=int(self.offx/TS); y0=int(self.offy/TS)
        x1=int((self.offx+MAP_W)/TS)+1; y1=int((self.offy+MAP_H)/TS)+1
        for tx in range(x0,x1+1):
            for ty in range(y0,y1+1): req_tile(self.zoom,tx%n,ty)

    def _zoom(self, d, pvx=None, pvy=None):
        if pvx is None: pvx=MAP_W//2
        if pvy is None: pvy=MAP_H//2
        nz=max(2,min(19,self.zoom+d))
        if nz==self.zoom: return
        la,lo=self.s2ll(pvx,pvy)
        self.zoom=nz; n=2**nz
        px=(lo+180)/360*n*TS
        lr=math.radians(la)
        py=(1-math.log(math.tan(lr)+1/math.cos(lr))/math.pi)/2*n*TS
        self.offx=px-pvx; self.offy=py-pvy
        self._reproj(); self._req_tiles()

    def _reproj(self):
        for t in self.tris:
            t['verts'] = [self.ll2s(la,lo) for la,lo in t['lls']]
            for abd in t['abds']:
                abd['k1'] = self.ll2s(*abd['k1_ll'])
                abd['k2'] = self.ll2s(*abd['k2_ll'])
        self.placing = [
            dict(sc=self.ll2s(p['la'],p['lo']), la=p['la'], lo=p['lo'])
            for p in self.placing]

    # Üçgen yönetimi
    def _build_abds(self, lls):
        raw, vrep = compute_all_abds(lls)
        lines = []
        for r in raw:
            lbl, k1l, k2l = self.apool.take()
            col = ABD_COLS[len(lines) % len(ABD_COLS)]
            lines.append(dict(
                k1    = self.ll2s(*r['k1_ll']),
                k2    = self.ll2s(*r['k2_ll']),
                k1_ll = r['k1_ll'], k2_ll = r['k2_ll'],
                vi=r['vi'], x=r['x'], y=r['y'],
                e1_idx=r['e1_idx'], e2_idx=r['e2_idx'],
                lbl=lbl, k1l=k1l, k2l=k2l, col=col
            ))
        return lines, vrep

    def _edge_labels(self, vl):
        return [vl[0].lower(), vl[1].lower(), vl[2].lower()]

    def _tri_edge_lengths(self, lls):
        a,b,c = lls
        return haversine(*a,*b), haversine(*b,*c), haversine(*c,*a)

    def _add_tri(self):
        sc   = [p['sc'] for p in self.placing]
        lls  = [(p['la'],p['lo']) for p in self.placing]
        vl   = self.vpool.take(3)
        if len(vl)<3: self.notif_show('Harf havuzu dolu!'); self.placing=[]; return
        ti   = len(self.tris)
        ec   = TRI_ECOLS[ti % len(TRI_ECOLS)]
        abds, vrep = self._build_abds(lls)
        self.tris.append(dict(verts=sc, lls=lls, vl=vl, ec=ec, abds=abds, vrep=vrep))
        self.placing = []
        self.notif_show(f'Üçgen {"".join(vl)} oluştu – {len(abds)} ABD bulundu')

    def _del_placing(self):
        if self.placing: self.placing.pop(); self.notif_show('Son nokta silindi')

    def _del_tri(self, ti):
        t = self.tris[ti]
        self.vpool.release(t['vl'])
        self.apool.release([a['lbl'] for a in t['abds']])
        if self.sel and self.sel[0]==ti: self.sel=None
        self.locked  = {k for k in self.locked  if k[0]!=ti}
        self.extmap  = {k:v for k,v in self.extmap.items() if k[0]!=ti}
        self.tris.pop(ti)
        self.notif_show('Son üçgen silindi')

    # ABD uzatma
    def _ext(self, ti, ai):
        abd = self.tris[ti]['abds'][ai]
        k1,k2 = abd['k1'],abd['k2']; sl=dist(k1,k2)
        if sl<1e-6: return k1,k2
        dx=(k2[0]-k1[0])/sl; dy=(k2[1]-k1[1])/sl
        key=(ti,ai)
        base = 0.50+self.extmap.get(key,0) if key==self.sel else 0.25
        e = sl*base
        return (k1[0]-dx*e, k1[1]-dy*e), (k2[0]+dx*e, k2[1]+dy*e)

    def _ext_len_m(self, ti, ai):
        p1,p2 = self._ext(ti,ai)
        return haversine(*self.s2ll(p1[0],p1[1]), *self.s2ll(p2[0],p2[1]))

    def _hit(self, mx, my):
        for ti,t in enumerate(self.tris):
            for ai in range(len(t['abds'])):
                p1,p2 = self._ext(ti,ai)
                if seg_pt_dist((mx,my),p1,p2)<9: return (ti,ai)
        return None

    # Çizim yardımcıları
    def _dashed(self, surf, col, p1, p2, w=2, d=10, g=6):
        p1=(float(p1[0]),float(p1[1])); p2=(float(p2[0]),float(p2[1]))
        tot = dist(p1,p2)
        if tot<0.5: return
        dx=(p2[0]-p1[0])/tot; dy=(p2[1]-p1[1])/tot
        pos=0.0; draw=True
        while pos<tot:
            end=min(pos+(d if draw else g),tot)
            if draw:
                pygame.draw.line(surf,col,
                    (int(p1[0]+dx*pos),int(p1[1]+dy*pos)),
                    (int(p1[0]+dx*end),int(p1[1]+dy*end)),w)
            pos=end; draw=not draw

    def _lbl_bg(self, surf, font, text, x, y, tc, alpha=210):
        t  = font.render(text,True,tc)
        bg = pygame.Surface((t.get_width()+8,t.get_height()+4),pygame.SRCALPHA)
        bg.fill((0,0,0,alpha))
        surf.blit(bg,(int(x)-4,int(y)-2))
        surf.blit(t, (int(x),  int(y)))

    # Harita
    def draw_map(self, surf):
        n=2**self.zoom
        x0=int(self.offx/TS); y0=int(self.offy/TS)
        x1=int((self.offx+MAP_W)/TS)+1; y1=int((self.offy+MAP_H)/TS)+1
        for tx in range(x0,x1+1):
            for ty in range(y0,y1+1):
                sx=int(tx*TS-self.offx); sy=int(ty*TS-self.offy)
                with _tlock: tile=_tcache.get((self.zoom,tx%n,ty))
                if tile: surf.blit(tile,(sx,sy))
                else:
                    pygame.draw.rect(surf,(210,215,220),(sx,sy,TS,TS))
                    pygame.draw.rect(surf,(195,200,208),(sx,sy,TS,TS),1)
                    req_tile(self.zoom,tx%n,ty)

    # Üçgen ve ABD'nin veya ABD'lerin çizimi
    def draw_tris(self, surf):
        for ti,t in enumerate(self.tris):
            V=t['verts']; vl=t['vl']; ec=t['ec']; abds=t['abds']
            el=self._edge_labels(vl)
            has_sel = self.sel and self.sel[0]==ti
            elens   = self._tri_edge_lengths(t['lls'])

            # Kenarlar
            for idx,(i,j,opp) in enumerate([(0,1,2),(1,2,0),(2,0,1)]):
                pygame.draw.line(surf,ec[idx],
                    (int(V[i][0]),int(V[i][1])),(int(V[j][0]),int(V[j][1])),3)
                mx2=(V[i][0]+V[j][0])/2; my2=(V[i][1]+V[j][1])/2
                lbl = el[opp] + (f' = {fmt_m(elens[idx])}' if has_sel else '')
                self._lbl_bg(surf,self.F['sm'],lbl,mx2-5,my2-8,ec[idx],200)

            # ABD çizgileri
            for ai,abd in enumerate(abds):
                key=(ti,ai); is_sel=(self.sel==key)
                if has_sel and not is_sel: continue
                col=abd['col']
                p1,p2=self._ext(ti,ai)

                if is_sel:
                    pygame.draw.line(surf,col,
                        (int(p1[0]),int(p1[1])),(int(p2[0]),int(p2[1])),3)
                    if key in self.locked:
                        m=((p1[0]+p2[0])/2,(p1[1]+p2[1])/2)
                        pygame.draw.circle(surf,col,(int(m[0]),int(m[1])),8,2)
                    ext_len = self._ext_len_m(ti,ai)
                    ls = f'|{abd["lbl"]}| = {fmt_m(ext_len)}'
                    mx2=(abd['k1'][0]+abd['k2'][0])/2; my2=(abd['k1'][1]+abd['k2'][1])/2
                    self._lbl_bg(surf,self.F['sm'],ls,mx2-65,my2-22,YELLOW,220)
                else:
                    self._dashed(surf,col,p1,p2)

                for kp,kl in [(abd['k1'],abd['k1l']),(abd['k2'],abd['k2l'])]:
                    kx,ky=int(kp[0]),int(kp[1])
                    pygame.draw.circle(surf,col,(kx,ky),5)
                    pygame.draw.circle(surf,WHITE,(kx,ky),2)
                    self._lbl_bg(surf,self.F['sm'],kl,kx+5,ky+3,(220,220,220),170)

                mx2=(abd['k1'][0]+abd['k2'][0])/2; my2=(abd['k1'][1]+abd['k2'][1])/2
                self._lbl_bg(surf,self.F['ml'],abd['lbl'],mx2+8,my2-9,col,190)

                if is_sel and self.show_lbl:
                    try:
                        a1,pp1,a2,pp2,c1,c2 = partition_geo(
                            t['lls'],abd['k1_ll'],abd['k2_ll'],
                            abd['e1_idx'],abd['e2_idx'],
                            t['verts'],abd['k1'],abd['k2'])
                        for txt,cx2,cy2 in [
                            (f'Alan={fmt_m2(a1)}  Çevre={fmt_m(pp1)}',c1[0],c1[1]),
                            (f'Alan={fmt_m2(a2)}  Çevre={fmt_m(pp2)}',c2[0],c2[1])]:
                            t3=self.F['sm'].render(txt,True,WHITE)
                            bg=pygame.Surface((t3.get_width()+10,t3.get_height()+6),pygame.SRCALPHA)
                            bg.fill((0,0,0,210))
                            surf.blit(bg,(int(cx2)-t3.get_width()//2-5,int(cy2)-t3.get_height()//2-3))
                            surf.blit(t3,(int(cx2)-t3.get_width()//2,int(cy2)-t3.get_height()//2))
                    except: pass

            # Köşeler
            for i,(vx,vy) in enumerate(V):
                vc=VCOLS[i%len(VCOLS)]
                pygame.draw.circle(surf,vc,(int(vx),int(vy)),8)
                pygame.draw.circle(surf,WHITE,(int(vx),int(vy)),5)
                pygame.draw.circle(surf,vc,(int(vx),int(vy)),3)
                self._lbl_bg(surf,self.F['bold'],vl[i],vx+10,vy-12,vc,200)

        for i,p in enumerate(self.placing):
            px,py=int(p['sc'][0]),int(p['sc'][1])
            ch=self.vpool.peek_next(i)
            pygame.draw.circle(surf,(230,60,60),(px,py),8)
            pygame.draw.circle(surf,WHITE,(px,py),5)
            pygame.draw.circle(surf,(210,40,40),(px,py),3)
            self._lbl_bg(surf,self.F['bold'],ch,px+10,py-12,(230,60,60),200)

    # Kullanıcı Panel
    def draw_panel(self):
        sc=self.screen
        pygame.draw.rect(sc,PANEL_BG,(0,0,PANEL_W,SH))
        pygame.draw.line(sc,PANEL_LINE,(PANEL_W-2,0),(PANEL_W-2,SH),2)

        def txt(s,x,y,fn='med',col=PANEL_TXT):
            t=self.F[fn].render(s,True,col); sc.blit(t,(int(x),int(y)))
        def hl(y): pygame.draw.line(sc,PANEL_LINE,(5,int(y)),(PANEL_W-5,int(y)))

        y=10
        txt('ABD Teoremi',8,y,'title',BLUE); y+=22
        txt('İle Rota Belirlenmesi',6,y,'sm',PANEL_DIM); y+=18
        hl(y); y+=8

        rem=3-len(self.placing)
        if rem>0: txt(f'{rem} nokta koy (Sol click)',8,y,'med',(100,200,255)); y+=22
        hl(y); y+=8

        txt('Fare Konumu:',8,y,'sm',PANEL_DIM); y+=17
        txt(f'  Boylam(X): {self.mlon:.6f}',8,y,'sm',PANEL_TXT); y+=14
        txt(f'  Enlem (Y): {self.mlat:.6f}',8,y,'sm',PANEL_TXT); y+=18
        hl(y); y+=8

        txt('Koordinat ile Nokta Ekle:',8,y,'sm',PANEL_DIM); y+=16
        txt('Boylam (X):',8,y,'sm',PANEL_TXT); y+=14
        rx=pygame.Rect(8,int(y),PANEL_W-16,22)
        pygame.draw.rect(sc,PANEL_INP,rx)
        pygame.draw.rect(sc,BLUE if self.afld=='x' else PANEL_LINE,rx,1)
        txt(self.inx+('|' if self.afld=='x' else ''),rx.x+4,rx.y+4,'sm',PANEL_TXT)
        self._rxr=rx; y+=26

        txt('Enlem (Y):',8,y,'sm',PANEL_TXT); y+=14
        ry=pygame.Rect(8,int(y),PANEL_W-16,22)
        pygame.draw.rect(sc,PANEL_INP,ry)
        pygame.draw.rect(sc,BLUE if self.afld=='y' else PANEL_LINE,ry,1)
        txt(self.iny+('|' if self.afld=='y' else ''),ry.x+4,ry.y+4,'sm',PANEL_TXT)
        self._ryr=ry; y+=26

        txt('Enter:ekle | Del:son noktayı sil | N+Del:son üçgeni sil',5,y,'sm',PANEL_DIM); y+=20
        hl(y); y+=8

        # Seçili ABD + köşe analizi
        if self.sel:
            ti,ai=self.sel
            if ti<len(self.tris) and ai<len(self.tris[ti]['abds']):
                abd   = self.tris[ti]['abds'][ai]
                t_obj = self.tris[ti]
                txt(f'Seçili ABD: {abd["lbl"]}',8,y,'bold',abd['col']); y+=22
                txt(f'  Uzunluk: {fmt_m(self._ext_len_m(ti,ai))}',8,y,'sm',PANEL_TXT); y+=16

                el    = self._edge_labels(t_obj['vl'])
                elens = self._tri_edge_lengths(t_obj['lls'])
                txt('Kenar uzunlukları:',8,y,'sm',PANEL_DIM); y+=14
                for lab,length in zip(el,elens):
                    txt(f'  {lab} = {fmt_m(length)}',8,y,'sm',PANEL_TXT); y+=13
                y+=4

                for kp_ll,kl in [(abd['k1_ll'],abd['k1l']),(abd['k2_ll'],abd['k2l'])]:
                    txt(f'{kl}:',10,y,'sm',PANEL_DIM); y+=14
                    txt(f'  X={kp_ll[1]:.6f}',10,y,'sm',PANEL_TXT); y+=13
                    txt(f'  Y={kp_ll[0]:.6f}',10,y,'sm',PANEL_TXT); y+=15
                if self.sel in self.locked:
                    txt('Kitlendi',10,y,'bold',RED_BR); y+=20
                hl(y); y+=8

                # Köşe analizi raporu (PDF İspat §8)
                vrep = t_obj.get('vrep',[])
                if vrep:
                    txt('Köşe Analizi:',8,y,'sm',PANEL_DIM); y+=15
                    vnames_map = {0:'A',1:'B',2:'C'}
                    for vname, D, a_m, b_m, c_m, cnt in vrep:
                        if D < 0:
                            grp_info = 'Δ<0 → ABD YOK'
                            col_d = (200,80,80)
                        else:
                            # Gruplama: b > a > c (G2=1 ABD) veya b > c > a (G3=2 ABD)
                            sides = sorted([a_m,b_m,c_m], reverse=True)
                            grp = '?'
                            if sides[0]==b_m and sides[1]==a_m: grp='Grup2(1ABD)'
                            elif sides[0]==b_m and sides[1]==c_m: grp='Grup3(2ABD)'
                            elif sides[0]==a_m: grp='Grup1(0ABD)'
                            grp_info = f'Δ={D:.0f} {grp} →{cnt}✓'
                            col_d = (80,210,80) if cnt>0 else (200,160,60)
                        txt(f'  K.{vname}: {grp_info}',8,y,'sm',col_d); y+=14
                    hl(y); y+=8

        if self.tris:
            txt('Üçgenler:',8,y,'sm',PANEL_DIM); y+=16
            for t in self.tris:
                txt(f'  {"".join(t["vl"])}: {len(t["abds"])} ABD',8,y,'sm',PANEL_TXT); y+=15
            hl(y); y+=8

        for k,v in [('N+T','Yeni üçgen'),('N+Del','Son üçgeni sil'),
                    ('K','Kilitle/aç'),('G','Yazıları gizle/göster'),
                    ('+/-','ABDyi uzat/kısalt'),('Del','Son noktayı sil'),
                    ('Esc','Seçimi iptal')]:
            txt(f'{k}: {v}',8,y,'sm',PANEL_DIM); y+=15

        hb=pygame.Rect(8,SH-50,PANEL_W-16,36)
        pygame.draw.rect(sc,(35,55,95),hb,border_radius=6)
        pygame.draw.rect(sc,BLUE,hb,2,border_radius=6)
        ht=self.F['bold'].render('?  Kontroller',True,PANEL_TXT)
        sc.blit(ht,(hb.x+(hb.w-ht.get_width())//2,hb.y+(hb.h-ht.get_height())//2))
        self._hbr=hb

    def draw_zoom(self):
        sc=self.screen; B=38; M=12; bx=SW-M-B
        self._zir=pygame.Rect(bx,SH-M-B*2-6,B,B)
        self._zor=pygame.Rect(bx,SH-M-B,B,B)
        for r,s in [(self._zir,'+'),(self._zor,'-')]:
            pygame.draw.rect(sc,(35,45,65),r,border_radius=5)
            pygame.draw.rect(sc,PANEL_LINE,r,2,border_radius=5)
            t=self.F['lg'].render(s,True,PANEL_TXT)
            sc.blit(t,(r.x+(r.w-t.get_width())//2,r.y+(r.h-t.get_height())//2))
        zt=self.F['sm'].render(f'Zoom:{self.zoom}',True,PANEL_TXT)
        self.screen.blit(zt,(bx-zt.get_width()-6,SH-M-B+(B-zt.get_height())//2))

    def draw_help(self):
        ov=pygame.Surface((SW,SH),pygame.SRCALPHA); ov.fill((0,0,0,160))
        self.screen.blit(ov,(0,0))
        DW,DH=800,580; DX=(SW-DW)//2; DY=(SH-DH)//2
        pygame.draw.rect(self.screen,(18,23,36),(DX,DY,DW,DH),border_radius=10)
        pygame.draw.rect(self.screen,BLUE,(DX,DY,DW,DH),2,border_radius=10)
        t=self.F['title'].render('Kontroller – ABD Teoremi v8',True,BLUE)
        self.screen.blit(t,(DX+(DW-t.get_width())//2,DY+12))
        rows=[
            ('Sol Tık (harita)','3 nokta'),
            ('','Grup2(b>a>c)->1ABD  Grup3(b>c>a)→2ABD  Δ<0→0ABD'),
            ('Sol Tık (ABD)','Seç → düzgün çizgi + uzunluk + alan + çevre'),
            ('Sağ Tık+Sürükle','Haritayı kaydır'),
            ('Fare Tekerleği','Yakınlaştır / uzaklaştır'),
            ('+ (ABD seçili)','ABD\'yi %10 uzat (uzunluk artar)'),
            ('- (ABD seçili)','ABD\'yi %10 kısalt'),
            ('K','Kilitle / kilit aç'),
            ('G','Alan+çevre yazılarını göster/gizle'),
            ('N basılı + T','Yeni üçgen modu'),
            ('N basılı + Del','Son üçgeni sil'),
            ('Del','Son noktayı sil'),
            ('Esc','Seçimi iptal'),
            ('Ctrl+C+X / Ctrl+V+X','Boylam kopyala / yapıştır'),
            ('Ctrl+C+Y / Ctrl+V+Y','Enlem kopyala / yapıştır'),
            ('Enter','Koordinatla nokta ekle'),
        ]
        y=DY+42
        for k,v in rows:
            kt=self.F['sm'].render((k+':') if k else ' ',True,BLUE if k else PANEL_DIM)
            vt=self.F['sm'].render(v,True,PANEL_TXT if k else PANEL_DIM)
            self.screen.blit(kt,(DX+20,y)); self.screen.blit(vt,(DX+255,y)); y+=22
        ct=self.F['sm'].render('Herhangi bir tuşa basın veya dışarı tıklayın.',True,PANEL_DIM)
        self.screen.blit(ct,(DX+(DW-ct.get_width())//2,DY+DH-25))

    def draw_notif(self):
        if not self.notif: return
        if time.time()-self.ntime>3.5: self.notif=''; return
        is_err=self.notif.startswith('HATA')
        col=RED_BR if is_err else PANEL_TXT
        t=self.F['med'].render(self.notif,True,col)
        pad=10; rx=pygame.Rect(PANEL_W+10,10,t.get_width()+pad*2,t.get_height()+pad)
        pygame.draw.rect(self.screen,(28,38,60),rx,border_radius=5)
        pygame.draw.rect(self.screen,RED_BR if is_err else BLUE,rx,1,border_radius=5)
        self.screen.blit(t,(rx.x+pad,rx.y+pad//2))

    def notif_show(self,s): self.notif=s; self.ntime=time.time()

    # Olaylar 
    def events(self):
        for ev in pygame.event.get():
            if ev.type==pygame.QUIT: return False

            elif ev.type==pygame.MOUSEMOTION:
                mx,my=ev.pos; mmx=mx-PANEL_W
                if mmx>=0:
                    la,lo=self.s2ll(mmx,my); self.mlat,self.mlon=la,lo
                if self.drag and self.dstart:
                    dx2=mx-self.dstart[0]; dy2=my-self.dstart[1]
                    self.offx=self.doffs[0]-dx2; self.offy=self.doffs[1]-dy2
                    self._reproj(); self._req_tiles()

            elif ev.type==pygame.KEYUP: self.held.discard(ev.key)

            elif ev.type==pygame.KEYDOWN:
                self.held.add(ev.key)
                if self.show_help: self.show_help=False; continue
                if self.afld is not None: self._text_inp(ev); continue

                mods=pygame.key.get_mods(); ctrl=bool(mods&pygame.KMOD_CTRL)
                if ctrl:
                    if ev.key==pygame.K_x:
                        if pygame.K_c in self.held:
                            self.cx=self.mlon; self.notif_show(f'X koordinatı kopyalandı: {self.mlon:.6f}')
                        elif pygame.K_v in self.held and self.cx is not None:
                            self.inx=f'{self.cx:.6f}'; self.afld='x'
                    elif ev.key==pygame.K_y:
                        if pygame.K_c in self.held:
                            self.cy=self.mlat; self.notif_show(f'Y koordinatı kopyalandı: {self.mlat:.6f}')
                        elif pygame.K_v in self.held and self.cy is not None:
                            self.iny=f'{self.cy:.6f}'; self.afld='y'
                    continue

                if ev.key==pygame.K_DELETE:
                    if pygame.K_n in self.held:
                        if self.tris: self._del_tri(len(self.tris)-1)
                        else: self.notif_show('Silinecek üçgen yok')
                    else:
                        self._del_placing()
                elif ev.key==pygame.K_ESCAPE: self.sel=None
                elif ev.key==pygame.K_k:
                    if self.sel:
                        if self.sel in self.locked:
                            self.locked.discard(self.sel); self.notif_show('Kilit açıldı')
                        else:
                            self.locked.add(self.sel); self.notif_show('Seçili ABD Kitlendi')
                elif ev.key==pygame.K_g: self.show_lbl=not self.show_lbl
                elif ev.key==pygame.K_t:
                    if pygame.K_n in self.held:
                        self.placing=[]; self.sel=None; self.notif_show('Yeni üçgen modu')
                elif ev.key in (pygame.K_PLUS,pygame.K_KP_PLUS,pygame.K_EQUALS):
                    if self.sel: self.extmap[self.sel]=self.extmap.get(self.sel,0)+0.10
                    else: self._zoom(+1)
                elif ev.key in (pygame.K_MINUS,pygame.K_KP_MINUS):
                    if self.sel: self.extmap[self.sel]=max(self.extmap.get(self.sel,0)-0.10,-0.49)
                    else: self._zoom(-1)

            elif ev.type==pygame.MOUSEBUTTONUP:
                if ev.button==3: self.drag=False

            elif ev.type==pygame.MOUSEBUTTONDOWN:
                mx,my=ev.pos; mmx=mx-PANEL_W
                if ev.button==1:
                    if self.show_help: self.show_help=False; continue
                    if self._zir.collidepoint(mx,my): self._zoom(+1,MAP_W//2,MAP_H//2); continue
                    if self._zor.collidepoint(mx,my): self._zoom(-1,MAP_W//2,MAP_H//2); continue
                    if self._hbr.collidepoint(mx,my): self.show_help=True; continue
                    if mx<PANEL_W:
                        if self._rxr.collidepoint(mx,my): self.afld='x'
                        elif self._ryr.collidepoint(mx,my): self.afld='y'
                        else: self.afld=None
                        continue
                    if mmx>=0:
                        hit=self._hit(mmx,my)
                        if hit: self.sel=hit
                        else:
                            self.afld=None
                            la,lo=self.s2ll(mmx,my)
                            self.placing.append(dict(sc=(mmx,my),la=la,lo=lo))
                            if len(self.placing)==3: self._add_tri()
                elif ev.button==3:
                    self.drag=True; self.dstart=(mx,my); self.doffs=(self.offx,self.offy)
                elif ev.button==4:
                    if mmx>=0: self._zoom(+1,mmx,my)
                elif ev.button==5:
                    if mmx>=0: self._zoom(-1,mmx,my)
        return True

    def _text_inp(self,ev):
        fld=self.afld
        if ev.key==pygame.K_BACKSPACE:
            if fld=='x': self.inx=self.inx[:-1]
            else: self.iny=self.iny[:-1]
        elif ev.key==pygame.K_TAB: self.afld='y' if fld=='x' else 'x'
        elif ev.key==pygame.K_ESCAPE: self.afld=None
        elif ev.key==pygame.K_RETURN: self._panel_add()
        elif ev.unicode and ev.unicode in '0123456789.-':
            if fld=='x': self.inx+=ev.unicode
            else: self.iny+=ev.unicode

    def _panel_add(self):
        try: lo=float(self.inx); la=float(self.iny)
        except ValueError: self.notif_show('HATA: Geçersiz sayı'); return
        try: validate_ll(la,lo)
        except ValueError as e: self.notif_show(f'HATA: {e}'); return
        sx,sy=self.ll2s(la,lo)
        self.placing.append(dict(sc=(sx,sy),la=la,lo=lo))
        self.inx=''; self.iny=''; self.afld=None
        if len(self.placing)==3: self._add_tri()

    # Ana döngü 
    def run(self):
        running=True
        while running:
            running=self.events()
            self.screen.fill((195,200,210))
            ms=self.screen.subsurface(pygame.Rect(PANEL_W,0,MAP_W,MAP_H))
            self.draw_map(ms); self.draw_tris(ms)
            self.draw_panel(); self.draw_zoom()
            ct=self.F['sm'].render(f'X:{self.mlon:.5f}  Y:{self.mlat:.5f}',True,(30,30,30))
            bg=pygame.Surface((ct.get_width()+12,18),pygame.SRCALPHA)
            bg.fill((255,255,255,210))
            self.screen.blit(bg,(PANEL_W+5,MAP_H-20))
            self.screen.blit(ct,(PANEL_W+9,MAP_H-19))
            self.draw_notif()
            if self.show_help: self.draw_help()
            pygame.display.flip()
            self.clock.tick(60)
        pygame.quit()

if __name__=='__main__':
    App().run()















