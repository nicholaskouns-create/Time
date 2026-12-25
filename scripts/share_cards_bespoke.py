#!/usr/bin/env python3
"""Spectral Folio share cards whose right panel is drawn from each page's own mathematics.

Run from the repository root:  python scripts/share_cards_bespoke.py [--twocodes path.json]
Writes assets/share/sf-v5-<slug>.png and points each page's og:image / twitter:image at it.
Same frame as scripts/share_metadata.py (paper field, teal panel, AIMS / Spectral Folio rules).
"""
import argparse, html, json, math, re
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont

BASE = 'https://nicholaskouns-create.github.io/Time/'
PAPER, INK, TEAL, MINT, APRICOT, RULE, DIM = '#f6f4ed', '#152727', '#103b3c', '#99f4cc', '#ffad68', '#b5c0b7', '#49716c'
S = 2  # supersampling
FD = Path('/usr/share/fonts/truetype/dejavu')
def sans(n): return ImageFont.truetype(str(FD / 'DejaVuSans.ttf'), n * S)
def serif(n): return ImageFont.truetype(str(FD / 'DejaVuSerif.ttf'), n * S)

# ---------- the carrier, for panels that plot real quantities ----------
def carrier():
    m = np.arange(2, -3, -1); Jp = np.zeros((5, 5))
    for k in range(1, 5): Jp[k - 1, k] = math.sqrt(6 - m[k] * (m[k] + 1))
    Jz = np.diag(m).astype(float); I = np.eye(5)
    def tot(A): return np.kron(np.kron(A, I), I) + np.kron(np.kron(I, A), I) + np.kron(np.kron(I, I), A)
    P_, Z = tot(Jp), tot(Jz)
    C = Z @ Z + (P_ @ P_.T + P_.T @ P_) / 2
    w, V = np.linalg.eigh(C); lab = np.rint(w)
    P47 = V[:, (lab == 6) | (lab == 30)] @ V[:, (lab == 6) | (lab == 30)].T
    return C, P47

# ---------- frame ----------
def frame(title, desc, label):
    im = Image.new('RGB', (1200 * S, 630 * S), PAPER); d = ImageDraw.Draw(im)
    s = lambda *v: tuple(x * S for x in v)
    d.rectangle(s(35, 35, 1164, 594), outline=RULE, width=S)
    d.rectangle(s(790, 36, 1163, 593), fill=TEAL)
    d.text(s(68, 67), 'AIMS RESEARCH INSTITUTE', font=sans(22), fill=TEAL)
    d.line(s(68, 110, 752, 110), fill=RULE, width=S)
    def wrap(txt, ft, width):
        out, line = [], ''
        for w in txt.split():
            t = (line + ' ' + w).strip()
            if d.textlength(t, font=ft) <= width * S: line = t
            else: out.append(line); line = w
        return out + [line] if line else out
    for size in (59, 53, 47, 41, 35):
        ft = serif(size); tl = wrap(title, ft, 677)
        if len(tl) <= 3: break
    assert len(tl) <= 3, title
    y = 145
    for l in tl: d.text(s(68, y), l, font=ft, fill=INK); y += size + 13
    df = sans(25); dl = wrap(desc, df, 670)
    assert len(dl) <= 3, (title, dl)            # descriptions are written to fit, never truncated
    y0 = max(365, y + 8)
    if y0 + 34 * len(dl) > 535: y0 = 535 - 34 * len(dl)
    for j, l in enumerate(dl): d.text(s(68, y0 + j * 34), l, font=df, fill=TEAL)
    d.text(s(68, 546), 'MATHEMATICAL CITY  /  SPECTRAL FOLIO', font=sans(20), fill=TEAL)
    lf = sans(17); d.text(((977 * S) - d.textlength(label, font=lf) / 2, 514 * S), label, font=lf, fill=PAPER)
    return im, d

CX, CY = 977, 300
def P(x, y): return (x * S, y * S)
def dot(d, x, y, r, fill): d.ellipse((S * (x - r), S * (y - r), S * (x + r), S * (y + r)), fill=fill)
def poly(d, pts, fill, w=2): d.line([P(x, y) for x, y in pts], fill=fill, width=int(w * S), joint='curve')

# ---------- panels ----------
def panel_clock(d):
    R = 128
    d.ellipse((S * (CX - R), S * (CY - R), S * (CX + R), S * (CY + R)), outline=DIM, width=2 * S)
    for k in range(47):
        a = -math.pi / 2 + k * math.tau / 47; r0 = R - (16 if k % 47 == 0 else 9)
        poly(d, [(CX + r0 * math.cos(a), CY + r0 * math.sin(a)), (CX + R * math.cos(a), CY + R * math.sin(a))], MINT, 2)
    for k in range(8):                       # the eight Matrix gate words, one per T tick (π/4)
        a = -math.pi / 2 + k * math.pi / 4; dot(d, CX + (R - 30) * math.cos(a), CY + (R - 30) * math.sin(a), 3.5, APRICOT if k == 1 else DIM)
    a = -math.pi / 2 + math.pi / 4
    poly(d, [(CX, CY), (CX + (R - 30) * math.cos(a), CY + (R - 30) * math.sin(a))], APRICOT, 4)
    dot(d, CX, CY, 7, APRICOT)
    f = sans(15); d.text(P(CX - 150, CY + 150), 'hand = phase between C = 6 and C = 30', font=f, fill=MINT)

def panel_rational(d):
    # Euler's nested brackets for π: L_n = partial sums of 2·Σ n!/(2n+1)!!, U_n = L_n + 4 t_{n+1}
    rows, Ln, tn = [], 0.0, 2.0
    for n in range(0, 12):
        Ln += tn; tn_next = tn * (n + 1) / (2 * n + 3); rows.append((Ln, Ln + 2 * tn_next)); tn = tn_next
    lo, hi = 2.0, 4.2
    X = lambda v: CX - 140 + (v - lo) / (hi - lo) * 280
    for j, (a, b) in enumerate(rows[:10]):
        y = CY - 135 + j * 27
        poly(d, [(X(a), y), (X(min(b, hi)), y)], MINT if j % 2 == 0 else APRICOT, 4)
    xp = X(math.pi); poly(d, [(xp, CY - 150), (xp, CY + 135)], PAPER, 1.5)
    f = sans(15); d.text(P(xp + 6, CY + 120), 'π', font=sans(20), fill=PAPER)
    d.text(P(CX - 140, CY + 150), 'n = 0 … 9', font=f, fill=MINT)

def panel_dial(d):
    R = 122
    for k in range(47):
        a = -math.pi / 2 + k * math.tau / 47
        col = MINT if k < 25 else APRICOT
        dot(d, CX + R * math.cos(a), CY + R * math.sin(a), 5.5, col)
    for k in range(7):                      # an SU(2)-respecting dial shows at most seven hours
        a = -math.pi / 2 + k * math.tau / 7
        dot(d, CX + 62 * math.cos(a), CY + 62 * math.sin(a), 7, PAPER)
    f = sans(15); d.text(P(CX - 150, CY + 150), '25 mint · 22 apricot', font=f, fill=MINT)
    d.text(P(CX + 26, CY + 150), '≤ 7 shown', font=f, fill=PAPER)

def panel_collective(d, rows):
    x0, x1, y0, y1 = CX - 150, CX + 150, CY + 120, CY - 120
    X = lambda n: x0 + n / 300 * (x1 - x0); Y = lambda v: y0 + v * (y1 - y0)
    poly(d, [(x0, y0), (x1, y0)], DIM, 1.5); poly(d, [(x0, y0), (x0, y1 - 8)], DIM, 1.5)
    poly(d, [(X(0), Y(1))] + [(X(r[0]), Y(min(1, r[3]))) for r in rows], DIM, 1.2)
    poly(d, [(X(0), Y(1))] + [(X(r[0]), Y(r[2])) for r in rows], APRICOT, 3.2)
    poly(d, [(X(0), Y(1))] + [(X(r[0]), Y(r[1])) for r in rows], MINT, 3.5)
    f = sans(15); d.text(P(x0 + 8, y1 - 30), 'ququint in M₂ · fidelity 1', font=f, fill=MINT)
    d.text(P(x0 + 110, CY - 10), 'clock hand · |⟨κ⟩| → 0', font=f, fill=APRICOT)
    d.text(P(x1 - 128, y0 + 10), '300 rotations', font=f, fill=PAPER)

def panel_geometry(d, P47):
    dg = np.diag(P47).reshape(5, 5, 5); dmax = dg.max()
    pts = []
    for x in range(5):
        for y in range(5):
            for z in range(5):
                u, v, w = x - 2, y - 2, z - 2
                px = CX + 40 * (u - w) * math.cos(math.pi / 6); py = CY - 8 + 40 * ((u + w) * 0.5 - v) * 0.82
                pts.append((u + w - v, px, py, dg[x, y, z]))
    for _, px, py, val in sorted(pts):
        r = 2.5 + 7.5 * val / dmax
        dot(d, px, py, r, MINT if val / dmax > 0.55 else (APRICOT if val / dmax > 0.3 else DIM))
    f = sans(15); d.text(P(CX - 150, CY + 162), 'dot size = exact density at each site', font=f, fill=MINT)

def panel_spectrum(d):
    mult = [(0, 1), (2, 9), (6, 25), (12, 28), (20, 27), (30, 22), (42, 13)]
    bw, x0, base = 34, CX - 132, CY + 120
    for j, (lam, k) in enumerate(mult):
        h = k / 28 * 220; x = x0 + j * 39
        d.rectangle((S * x, S * (base - h), S * (x + bw), S * base), fill=MINT if lam in (6, 30) else DIM)
        f = sans(13); t = str(lam); d.text(P(x + bw / 2 - d.textlength(t, font=f) / S / 2, base + 8), t, font=f, fill=PAPER)
    f = sans(15); d.text(P(CX - 132, CY + 150), 'C = 6, 30 → 25 + 22 = 47', font=f, fill=MINT)

def panel_hamiltonian(d):
    x0, x1, y0, y1 = CX - 150, CX + 150, CY + 120, CY - 120
    X = lambda t: x0 + t / 4 * (x1 - x0); Y = lambda v: y0 + v * (y1 - y0)
    poly(d, [(x0, y0), (x1, y0)], DIM, 1.5); poly(d, [(x0, y0), (x0, y1 - 8)], DIM, 1.5)
    ts = np.linspace(0, 4, 200)
    poly(d, [(X(t), Y(0.9)) for t in ts], PAPER, 3)                          # unitary preserves the Q-population
    poly(d, [(X(t), Y(0.9 * math.exp(-t))) for t in ts], APRICOT, 3)         # Lindblad: pQ(0)e^(−t)
    poly(d, [(X(t), Y(0.9 * math.exp(-2 * t))) for t in ts], MINT, 3)        # gradient: ‖Qψ‖² ≤ e^(−2t)‖Qψ(0)‖²
    f = sans(15)
    d.text(P(x1 - 70, Y(0.9) - 26), 'unitary', font=f, fill=PAPER)
    d.text(P(X(1.05) + 6, Y(0.9 * math.exp(-1.05)) - 22), 'Lindblad e⁻ᵗ', font=f, fill=APRICOT)
    d.text(P(x0 + 26, y0 - 26), 'gradient e⁻²ᵗ', font=f, fill=MINT)

def panel_omega(d):
    R = 112; names = [('Ω', 'ALIGN'), ('B', 'BIND'), ('A', 'COMMIT')]
    pts = [(CX + R * math.cos(-math.pi / 2 + k * math.tau / 3), CY + R * math.sin(-math.pi / 2 + k * math.tau / 3)) for k in range(3)]
    for k in range(3): poly(d, [pts[k], pts[(k + 1) % 3]], DIM, 2)
    # contraction toward x★ at ratio γ per turn (schematic of d(𝒪ⁿx₀, x★) ≤ γⁿ d(x₀, x★))
    g = 0.62; sp = [(CX + 88 * g ** (th / math.tau) * math.cos(th - math.pi / 2), CY + 88 * g ** (th / math.tau) * math.sin(th - math.pi / 2)) for th in np.linspace(0, 6 * math.tau, 600)]
    poly(d, sp, MINT, 2)
    dot(d, CX, CY, 6, APRICOT)
    for (x, y), (sym, word) in zip(pts, names):
        dot(d, x, y, 20, TEAL); d.ellipse((S * (x - 20), S * (y - 20), S * (x + 20), S * (y + 20)), outline=APRICOT, width=2 * S)
        f = serif(20); d.text(P(x - d.textlength(sym, font=f) / S / 2, y - 13), sym, font=f, fill=PAPER)
    f = sans(15); d.text(P(CX - 150, CY + 150), 'γ = αβ < 1 · unique x★', font=f, fill=MINT)

def panel_grid(d):
    x0, x1, y0, y1 = CX - 150, CX + 150, CY + 110, CY - 120
    X = lambda n: x0 + n / 220 * (x1 - x0); Y = lambda lg: y1 + (-lg) / 12 * (y0 - y1)
    poly(d, [(x0, y0), (x1, y0)], DIM, 1.5); poly(d, [(x0, y0), (x0, y1 - 8)], DIM, 1.5)
    q = 15 / 17
    poly(d, [(X(n), Y(n * math.log10(q))) for n in range(221)], MINT, 3.5)
    for n in range(0, 221, 22): dot(d, X(n), Y(n * math.log10(q)), 4, APRICOT)
    # 47 | 78 split bar
    bx, by = CX - 150, CY + 140; d.rectangle((S * bx, S * by, S * (bx + 300 * 47 / 125), S * (by + 12)), fill=MINT)
    d.rectangle((S * (bx + 300 * 47 / 125), S * by, S * (bx + 300), S * (by + 12)), fill=DIM)
    f = sans(15); d.text(P(CX - 150, CY + 156), '47 preserved · 78 attenuated', font=f, fill=MINT)
    d.text(P(x0 + 14, y1 - 8), '‖Γⁿ − P₄₇‖ = (15/17)ⁿ, log scale', font=f, fill=PAPER)

def panel_orbitals(d):
    # exact polar outlines r = |f(θ)|² of the real d orbitals in the xz plane (d_z², d_xz, d_x²−y²)
    k = math.sqrt(15 / (4 * math.pi)); k0 = math.sqrt(5 / (16 * math.pi)); R = 128
    fs = [(lambda t: (k0 * (3 * math.cos(t) ** 2 - 1)) ** 2, MINT), (lambda t: (k * math.sin(t) * math.cos(t)) ** 2, APRICOT), (lambda t: ((k / 2) * math.sin(t) ** 2) ** 2, PAPER)]
    mx = max(f(t) for f, _ in fs for t in np.linspace(0, math.tau, 721))
    for f, col in fs:
        pts = [(CX + R * f(t) / mx * math.sin(t), CY - R * f(t) / mx * math.cos(t)) for t in np.linspace(0, math.tau, 721)]
        poly(d, pts, col, 2.4)
    f = sans(15); d.text(P(CX - 150, CY + 150), 'd_z² · d_xz · d_x²−y²  (V₂ = d shell)', font=f, fill=MINT)

def panel_protocol(d):
    # the three references and the ratio: p_A = 1, p_C = 47/125, p_B = 0
    base, top, w = CY + 110, CY - 120, 64
    for k, (v, col, lab) in enumerate(((1.0, MINT, 'A'), (47 / 125, APRICOT, 'C'), (0.0, DIM, 'B'))):
        x = CX - 130 + k * 96; h = max(3, v * (base - top))
        d.rectangle((S * x, S * (base - h), S * (x + w), S * base), fill=col)
        f = sans(15); t = f'p_{lab} = {v:.3f}'.replace('1.000', '1').replace('0.000', '0')
        d.text(P(x + w / 2 - d.textlength(t, font=f) / S / 2, base - h - 24), t, font=f, fill=PAPER)
    f = sans(15); d.text(P(CX - 150, CY + 140), 'R = (p_C − p_B)/(p_A − p_B) = 47/125', font=f, fill=MINT)

# ---------- pages ----------
PAGES = [
    ('index.html', 'quantum-clock', 'The Quantum Clock', 'A qubit inside the 47-dimensional sector of V₂⊗³ that reads its own proper time and keeps it exactly through leak and recovery.', 'ONE TICK = T', panel_clock,
     'Clock face with the 47-cycle on the rim and the hand at one tick, π/4'),
    ('rational/index.html', 'rational-dial', 'Rational dial', "The clock's period, hand and signed time as exact fractions, with π enclosed by Euler's nested brackets.", 'π ∈ [Lₙ, Uₙ]', panel_rational,
     "Euler's nested brackets closing on π, depths 0 to 9"),
    ('dial/index.html', 'dial-47', 'A Dial of Forty-Seven Hours', 'The 47 protected states split 25 | 22. A dial that respects SU(2) shows at most seven of its forty-seven hours.', '25 | 22', panel_dial,
     'Forty-seven hours split 25 and 22, with the at most seven an SU(2) dial can show'),
    ('collective/index.html', 'collective', 'Collective noise and exchange', 'The protected ququint survives every collective rotation; the clock hand survives leak and recovery. Exchange is a universal gate set.', 'TWO CODES · ONE CARRIER', panel_collective,
     'Ququint fidelity holding at 1 while the clock-hand coherence falls under 300 collective rotations'),
    ('e47-geometry/index.html', 'e47-geometry', 'E₄₇ · Exact Spectral Geometry', 'The 125-site projector density of P₄₇, its slices, the exact SU(2) spectrum and the 15/17 contraction.', '⟨xyz|P₄₇|xyz⟩', panel_geometry,
     'The 5×5×5 lattice with each site sized by its exact projector density'),
    ('e47-transport-gradient/index.html', 'transport-gradient', 'E₄₇ · Invariant Transport–Gradient Dynamics', 'An exact 47-dimensional carrier with skew transport and strictly positive spatial-gradient dissipation.', '125 → 47', panel_spectrum,
     'Casimir spectrum of V₂⊗³ with the selected sectors C = 6 and C = 30'),
    ('hamiltonian-memory.html', 'hamiltonian-memory', 'E₄₇ · Hamiltonian Contraction and Quantum Memory', 'One ground space, three dynamics: spectral contraction, unitary evolution and engineered Lindblad relaxation.', 'THREE DYNAMICS', panel_hamiltonian,
     'Complement weight against time under gradient, Lindblad and unitary dynamics'),
    ('omega-ba/index.html', 'omega-ba', 'ΩBA · Triadic Coherence and E₄₇', 'Align, bind, commit: a triadic contraction with a unique fixed point, and the 47-dimensional spectral invariant.', 'ΩBA', panel_omega,
     'The three stages Ω, B, A and the contraction toward the fixed point'),
    ('research/grid-stability-formalism/index.html', 'grid-stability', 'E₄₇ · Power-System Stability and Spectral Convergence', '47 dimensions preserved exactly and 78 attenuated at the rate (15/17)ⁿ.', 'q = 15/17', panel_grid,
     'The bound (15/17)ⁿ to 220 steps and the 47 | 78 dimension split'),
    ('orbitals/index.html', 'orbitals', 'E₄₇ is the ²D and ²H terms of the d³ shell', 'The carrier drawn as d-orbital charge clouds, checked three ways: the carrier, 120 Slater determinants, and the V III spectrum.', '²D · ²H', panel_orbitals,
     'Polar outlines of real d orbitals: each spin-2 factor of the carrier is the d shell'),
    ('trapped-ion/index.html', 'trapped-ion', 'Measuring Ωc = 47/125 on three trapped ions', 'Three reference states, one measurement built from exchange, and a ratio that cancels preparation, gate and readout noise.', 'THREE IONS · FIVE LEVELS', panel_protocol,
     'The three reference probabilities 1, 0.376 and 0, and the self-calibrating ratio'),
]

def set_or_add(s, key, value, attr):
    pat = r'(<meta\b[^>]*\b(?:name|property)\s*=\s*["\']' + re.escape(key) + r'["\'][^>]*\bcontent\s*=\s*)(["\'])(.*?)\2'
    if re.search(pat, s, re.I | re.S): return re.sub(pat, lambda m: m.group(1) + m.group(2) + html.escape(value, quote=True) + m.group(2), s, count=1, flags=re.I | re.S)
    tag = f'<meta {attr}="{key}" content="{html.escape(value, quote=True)}">\n'
    i = re.search(r'</head\s*>', s, re.I).start(); return s[:i] + tag + s[i:]

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--twocodes', default='/tmp/twocodes.json'); a = ap.parse_args()
    root = Path('.').resolve(); out = root / 'assets' / 'share'; out.mkdir(parents=True, exist_ok=True)
    C, P47 = carrier(); rows = json.loads(Path(a.twocodes).read_text())
    for page, slug, title, desc, label, fn, alt in PAGES:
        im, d = frame(title, desc, label)
        if fn is panel_collective: fn(d, rows)
        elif fn is panel_geometry: fn(d, P47)
        else: fn(d)
        im = im.resize((1200, 630), Image.LANCZOS)
        name = f'sf-v5-{slug}.png'; im.save(out / name)
        p = root / page; s = p.read_text(encoding='utf-8'); url = BASE + 'assets/share/' + name
        for key, val, attr in [('og:image', url, 'property'), ('og:image:width', '1200', 'property'), ('og:image:height', '630', 'property'), ('og:image:type', 'image/png', 'property'),
                               ('og:image:alt', f'{title} · {alt}', 'property'), ('twitter:card', 'summary_large_image', 'name'), ('twitter:image', url, 'name'), ('twitter:image:alt', f'{title} · {alt}', 'name')]:
            s = set_or_add(s, key, val, attr)
        p.write_text(s, encoding='utf-8'); print('card', name, '→', page)

if __name__ == '__main__': main()
