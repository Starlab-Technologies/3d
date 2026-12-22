# Koleno 90° z dvou polovin (dělené v rovině ohybu) pro Vents TT 100 T -> pozinková trubka 135–137 mm
# Konec u ventilátoru obejme přírubu ventilátoru drážkou (princip V-spony), konec u trubky = převlečná objímka.
# Poloviny se stahují šrouby M4 přes podélnou přírubu (šev). Vyžaduje: pip install manifold3d trimesh numpy
import math, numpy as np, trimesh
import manifold3d as mf
from manifold3d import Manifold, CrossSection

# ---------- parametry ----------
# příruba ventilátoru (změřeno): otvor 136, těleso ~140, příruba Ø148, tloušťka 3 mm u paty -> 2 mm na okraji
F_ri, F_body, F_ro = 68.0, 70.0, 74.0
F_t_base, F_t_edge = 3.0, 2.0
c_rad = 0.4          # radiální vůle drážky
lip_t = 3.0          # tloušťka zadního "zobáčku" za přírubou
col_ro = 77.0        # vnější poloměr objímky přes přírubu
W = 1.7              # stěna trubky
L_fan = 10.0         # rovný úsek za přírubou
R = 105.0            # poloměr ohybu v ose
ri = 68.0            # vnitřní poloměr kolena (Ø136)
# objímka na pozink
S_ri = 68.2          # Ø136,4 – při utažení mírně stáhne zvlněný plech
S_len = 38.0
S_stop_ri = 67.0     # doraz pro hranu plechu
S_tr = 5.0
# šev
t_seam = 4.5         # tloušťka podélné příruby na každé polovině
w_seam = 10.0        # šířka podélné příruby od stěny
hole_d = 4.5; nut_af = 7.2; nut_h = 3.3
SEG = 192

def rev(profile, deg=360):
    P = np.array(profile, float)
    area = 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])
    if area < 0: P = P[::-1]
    m = Manifold.revolve(CrossSection([P.tolist()]), SEG, deg)
    assert m.volume() > 0, "prázdný profil"
    return m

def along_y(m):  # osa Z -> +Y
    return m.rotate([-90, 0, 0])
def along_x(m):  # osa Z -> +X
    return m.rotate([0, 90, 0])

def back_u(r):   # zadní (zkosená) plocha příruby ventilátoru, u<0
    return -(F_t_base - (r - F_body) * (F_t_base - F_t_edge) / (F_ro - F_body))

# ---- konec u ventilátoru (profil r,u; u = osa ventilátoru, 0 = čelo příruby) ----
u_lip_front_in = back_u(F_body + c_rad)
u_lip_front_out = back_u(F_ro + c_rad)
u_lip_back = u_lip_front_in - lip_t
fan_end = rev([(F_ro + c_rad, 0), (F_ro + c_rad, u_lip_front_out),
               (F_body + c_rad, u_lip_front_in), (F_body + c_rad, u_lip_back),
               (col_ro, u_lip_back), (col_ro, 3), (ri + W, L_fan), (ri + W, L_fan + 0.7), (ri - 0.5, L_fan + 0.7), (ri - 0.5, 0.5), (ri, 0)][::-1])
fan_end = along_y(fan_end)

# ---- oblouk ----
C = np.array([R, L_fan, 0.0])
# Oblouk tažený po dráze. Uprostřed ohybu má profil ve vrcholu (kolmo na šev) lomený oblouk 45°
# se zploštělým vrcholem -> tiskne se bez podpěr. Na koncích plynule přechází do kruhu.
h_cap = 200.0         # bez zploštění: čistý lomený oblouk 45° (vrchol ~96 mm nad osou)
k_ramp = 22.0         # na kolika stupních ohybu se přechází z kruhu na lomený oblouk
def rho(phi, r, hc):
    s, c = abs(math.sin(phi)), abs(math.cos(phi))
    if s <= math.sqrt(0.5): return r
    return min(r * math.sqrt(2) / (c + s), hc / s)
def kfac(th):
    t = min(1.0, max(0.0, min(th, 90 - th) / k_ramp)); return t * t * (3 - 2 * t)
def sweep(r, hc, th0, th1, n_th=120, n_phi=SEG):
    ths = np.linspace(th0, th1, n_th); phis = np.linspace(0, 2 * np.pi, n_phi, endpoint=False)
    V = []
    for th in ths:
        al = math.radians(180 - th); n1 = np.array([math.cos(al), math.sin(al), 0.0]); n2 = np.array([0, 0, 1.0])
        p = C + R * n1; k = kfac(th)
        for ph in phis:
            rr = (1 - k) * r + k * rho(ph, r, hc)
            V.append(p + rr * (math.cos(ph) * n1 + math.sin(ph) * n2))
    V = np.array(V); F = []; M = n_phi
    for i in range(n_th - 1):
        for j in range(M):
            a, b, c, d = i*M + j, i*M + (j+1) % M, (i+1)*M + (j+1) % M, (i+1)*M + j
            F += [[a, b, c], [a, c, d]]
    for i, sgn in ((0, 1), (n_th - 1, -1)):
        ci = len(V); V = np.vstack([V, V[i*M:(i+1)*M].mean(0)])
        for j in range(M):
            F.append([ci, i*M + (j+1) % M, i*M + j] if sgn > 0 else [ci, i*M + j, i*M + (j+1) % M])
    t = trimesh.Trimesh(V, np.array(F), process=True); t.fix_normals()
    return Manifold(mf.Mesh(vert_properties=np.array(t.vertices, np.float32), tri_verts=np.array(t.faces, np.uint32)))
bend_out = sweep(ri + W, h_cap + W, 0, 90)
bend_in = sweep(ri, h_cap, -0.6, 90.6)

# ---- objímka na trubku (profil r,s; s od konce oblouku) ----
s_m = S_tr + S_len
sock = rev([(ri - 0.5, -0.7), (ri + W + 0.2, -0.7), (ri + W + 0.2, s_m), (ri - 0.5, s_m)])
P_s = np.array([R, L_fan + R, 0.0])
sock_out = along_x(sock).translate(P_s.tolist())
sock_void = rev([(0, -1), (ri, -1), (S_stop_ri, S_tr), (S_stop_ri, S_tr + 0.4),
                 (S_ri, S_tr + 0.8), (S_ri, s_m - 3), (S_ri + 1.0, s_m), (S_ri + 1.0, s_m + 5), (0, s_m + 5)])
sock_void = along_x(sock_void).translate(P_s.tolist())

# ---- voids ----
bore_fan = along_y(Manifold.cylinder(L_fan + 1, ri, ri, SEG).translate([0, 0, -1]))
fan_keepout = along_y(rev([(0, -80), (F_body + c_rad, -80), (F_body + c_rad, u_lip_front_in),
                           (F_ro + c_rad, u_lip_front_out), (F_ro + c_rad, 0), (0, 0)]))

body = fan_end + bend_out + sock_out

# ---- podélná příruba (šev) ----
outline = body.project().offset(w_seam)
plate = Manifold.extrude(outline, 2 * t_seam).translate([0, 0, -t_seam])
x_max = R + s_m
plate = plate ^ Manifold.cube([1000, 1000, 100]).translate([-500, u_lip_back, -50])
plate = plate ^ Manifold.cube([1000, 1000, 100]).translate([x_max - 1000, -500, -50])

solid = body + plate
solid = solid - bore_fan - bend_in - sock_void - fan_keepout

# ---- otvory M4 ----
holes = []
off = w_seam / 2
holes += [(-(col_ro + off), u_lip_back + 4.5), ((col_ro + off), u_lip_back + 4.5)]          # u ventilátoru
for a in (150, 120):                                                                          # vnější strana oblouku
    th = math.radians(a); rr = R + ri + W + off; holes.append((C[0] + rr * math.cos(th), C[1] + rr * math.sin(th)))
th = math.radians(135); rr = R - (ri + W + off); holes.append((C[0] + rr * math.cos(th), C[1] + rr * math.sin(th)))
for s in (14, s_m - 8):                                                                       # objímka na trubku
    for sg in (1, -1):
        holes.append((P_s[0] + s, P_s[1] + sg * (ri + W + 0.2 + off)))
for (x, y) in holes:
    solid = solid - Manifold.cylinder(40, hole_d / 2, hole_d / 2, 32).translate([x, y, -20])
    nut = Manifold.extrude(CrossSection.circle(nut_af / math.sqrt(3), 6), nut_h + 1).translate([x, y, -t_seam - 1])
    solid = solid - nut

def to_tm(m):
    me = m.to_mesh(); return trimesh.Trimesh(np.array(me.vert_properties)[:, :3], np.array(me.tri_verts), process=True)

big = 1000
top = solid ^ Manifold.cube([big, big, big]).translate([-big / 2, -big / 2, 0])
bot = solid ^ Manifold.cube([big, big, big]).translate([-big / 2, -big / 2, -big])
bot = bot.rotate([180, 0, 0])   # šev dolů na podložku; otočit, ne zrcadlit (zrcadlo dá druhou horní polovinu)
out = {}
for name, m in (("horni_hlavy_sroubu", top), ("dolni_matice", bot)):
    t = to_tm(m); t.apply_translation(-np.array([t.bounds.mean(0)[0], t.bounds.mean(0)[1], t.bounds[0][2]]))
    out[name] = t
    print(name, "watertight", t.is_watertight, "vol cm3", round(t.volume / 1000, 1), "bbox", t.extents.round(1))
    t.export(f"koleno_puleny_{name}.stl")
print("otvory:", len(holes))
