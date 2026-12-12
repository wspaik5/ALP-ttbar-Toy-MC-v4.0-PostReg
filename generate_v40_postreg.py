#!/usr/bin/env python3
"""v4.0 Post-Registration PDF generator. Every number is read from the registered outputs
(v40_prereg_results.json, v40_prereg_per_seed.csv), the analytic expectation frozen before the
run (analytic_expectations_v40.json), the published v3.7 per-seed file and the run log. No new
simulation is run."""
import os, io, json, csv, re, hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_CENTER, TA_JUSTIFY
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle,
                                HRFlowable, KeepTogether, Image as RLImage)
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase.pdfmetrics import registerFontFamily
import velo_geom_v40 as G

_DIR = os.path.dirname(os.path.abspath(__file__))
# ── styles (as v3.7) ──
for name, path in [('DejaVu', '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'),
                   ('DejaVu-Bold', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'),
                   ('DejaVu-Italic', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf'),
                   ('DejaVu-BoldItalic', '/usr/share/fonts/truetype/dejavu/DejaVuSans-BoldOblique.ttf')]:
    pdfmetrics.registerFont(TTFont(name, path))
registerFontFamily('DejaVu', normal='DejaVu', bold='DejaVu-Bold', italic='DejaVu-Italic', boldItalic='DejaVu-BoldItalic')
FONT, FONTB, FONTI = 'DejaVu', 'DejaVu-Bold', 'DejaVu-Italic'
BLUE = HexColor('#2c5f8a'); GREY = HexColor('#888888'); LTGREY = HexColor('#dddddd')
WHITE = HexColor('#ffffff'); LTYELLOW = HexColor('#fff8e1'); LTGREEN = HexColor('#e8f5e9')
sTitle = ParagraphStyle('T', fontName=FONTB, fontSize=16, leading=20, textColor=BLUE, alignment=TA_CENTER, spaceAfter=4*mm)
sSub = ParagraphStyle('S', fontName=FONT, fontSize=10, leading=13, textColor=GREY, alignment=TA_CENTER, spaceAfter=6*mm)
sSubMain = ParagraphStyle('SM', parent=sSub, fontSize=11, textColor=BLUE)
sH1 = ParagraphStyle('H1', fontName=FONTB, fontSize=13, leading=16, textColor=BLUE, spaceBefore=7*mm, spaceAfter=3*mm, keepWithNext=1)
sH2 = ParagraphStyle('H2', fontName=FONTB, fontSize=11, leading=14, textColor=BLUE, spaceBefore=4*mm, spaceAfter=2*mm, keepWithNext=1)
sBody = ParagraphStyle('B', fontName=FONT, fontSize=9, leading=12, alignment=TA_JUSTIFY, spaceAfter=2*mm)
sBullet = ParagraphStyle('Bu', parent=sBody, leftIndent=6*mm, firstLineIndent=-3*mm, spaceAfter=1.5*mm)
sCap = ParagraphStyle('C', fontName=FONTI, fontSize=8, leading=10, textColor=GREY, spaceAfter=3*mm, alignment=TA_JUSTIFY)
sFoot = ParagraphStyle('F', fontName=FONTI, fontSize=7.5, leading=10, textColor=GREY, alignment=TA_CENTER, spaceBefore=3*mm)
sBox = ParagraphStyle('Bx', parent=sBody, backColor=LTYELLOW, borderPadding=4, spaceBefore=2*mm, spaceAfter=4*mm)
sGreen = ParagraphStyle('G', parent=sBody, backColor=LTGREEN, borderPadding=4, spaceBefore=2*mm, spaceAfter=4*mm)
sTH = ParagraphStyle('TH', fontName=FONTB, fontSize=8, leading=10, textColor=WHITE)
sTD = ParagraphStyle('TD', fontName=FONT, fontSize=8, leading=10, alignment=TA_CENTER)
sTDL = ParagraphStyle('TDL', fontName=FONT, fontSize=8, leading=10, alignment=TA_LEFT)
sTDB = ParagraphStyle('TDB', fontName=FONTB, fontSize=8, leading=10, alignment=TA_CENTER)
lp, ffit, epss = "λ<sub>pos</sub>", "f<sub>fit</sub>", "ε*"
ULf, UL2, ULp, rho, ell = "UL<sub>full</sub>", "UL<sub>2s</sub>", "UL<sub>pos</sub>", "ρ", "ℓ"
t1ho, rhoho, ffho, e1ho = "t<sub>1</sub><super>ho</super>", "ρ<super>ho</super>", "f<sub>fit</sub><super>ho</super>", "ε<sub>1</sub><super>ho</super>"
X0 = "X/X<sub>0</sub>"


def P(t, s=sBody):
    return Paragraph(t, s)


def H(c):
    return [P(x, sTH) for x in c]


def table(h, rows, w):
    t = Table([h] + rows, colWidths=w, repeatRows=1)
    t.setStyle(TableStyle([('BACKGROUND', (0, 0), (-1, 0), BLUE), ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
                           ('GRID', (0, 0), (-1, -1), 0.4, LTGREY),
                           ('ROWBACKGROUNDS', (0, 1), (-1, -1), [WHITE, HexColor('#f7f9fc')]),
                           ('TOPPADDING', (0, 0), (-1, -1), 2), ('BOTTOMPADDING', (0, 0), (-1, -1), 2)]))
    return t


def pc(v, d=2):
    return f"{(v - 1) * 100:+.{d}f}%"




POST_DOI = '10.5281/zenodo.25116853'
PRE_DOI = '10.5281/zenodo.25037192'
V37_POST = '10.5281/zenodo.24999100'
V37_PRE = '10.5281/zenodo.24975644'
V36_POST = '10.5281/zenodo.24964324'
DATE = '2026-12-12'
AUTHOR = 'Won Shik Paik'
PRE_SHA = 'fb839fc5c8e4e31202e334c0cd3ca19332f6ab3ccc6c794fca44e0669b374f57'
RUNNER_MD5 = 'ce0ad3efd67139daa8af785354ce93dd'
ZIP_MD5 = '0020512b0641bd5e829bcab663c63031'

# ── inputs ──
RES = json.load(open(os.path.join(_DIR, 'v40_prereg_results.json')))
A = RES['aggregate']
PRED = {p['id']: p for p in RES['predictions']}
GATES = RES['gates']
ROWS = list(csv.DictReader(open(os.path.join(_DIR, 'v40_prereg_per_seed.csv'))))
AN = json.load(open(os.path.join(_DIR, 'analytic_expectations_v40.json')))
START = open(os.path.join(_DIR, 'registered_run_start_utc.txt')).read().strip()
LOG = open(os.path.join(_DIR, 'registered_run.log')).read()
MD5 = {f: hashlib.md5(open(os.path.join(_DIR, f), 'rb').read()).hexdigest()
       for f in ('v40_prereg_results.json', 'v40_prereg_per_seed.csv', 'v40_prereg_prediction_scorecard.csv')}
P37 = [r for r in csv.DictReader(open(os.path.join(_DIR, 'v37_prereg_per_seed.csv'))) if r['arm'] == 'M' and r['x'] == '0']


def a(g, k, arm='M', x=0):
    return A[f'geom={g},arm={arm},x={x}'][k]


def per(g, f, arm='M', x=0):
    return np.array([f(r) for r in ROWS if r['geom'] == g and r['arm'] == arm and r['x'] == str(x)])


fl = float
rho97V = per('V', lambda r: fl(r['ul2sho_0.970']) / fl(r['ul_full']))
rho98V = per('V', lambda r: fl(r['ul2sho_0.980']) / fl(r['ul_full']))
eps97V = per('V', lambda r: fl(r['eps1ho_0.970']))
eps97R = per('R', lambda r: fl(r['eps1ho_0.970']))
rulV = per('V', lambda r: fl(r['ul_pos']) / fl(r['ul_full']))
SfV, BfV = per('V', lambda r: fl(r['S_full'])).mean(), per('V', lambda r: fl(r['B_full'])).mean()
SpV, BpV = per('V', lambda r: fl(r['S_pos'])).mean(), per('V', lambda r: fl(r['B_pos'])).mean()
SfR, BfR = per('R', lambda r: fl(r['S_full'])).mean(), per('R', lambda r: fl(r['B_full'])).mean()
XG = (0, 25, 50, 100, 200, 400)
BfV_s = per('V', lambda r: fl(r['B_full'])); BpV_s = per('V', lambda r: fl(r['B_pos']))
Bp400 = per('V', lambda r: fl(r['B_pos']), x=400)
Ssig400 = float(np.mean(per('V', lambda r: fl(r['S_full']) / fl(r['S_pos']), x=400)))   # 3/S-only ratio UL_pos/UL_full
Ssig0 = float(np.mean(per('V', lambda r: fl(r['S_full']) / fl(r['S_pos']))))
EPS = ('0.980', '0.970', '0.965')
F_HO97_37 = float(np.mean([fl(r['ffitho_0.970']) for r in P37]))
R_HO97_37 = float(np.mean([fl(r['ul2sho_0.970']) / fl(r['ul_full']) for r in P37]))
saveV, saveR = 1 - a('V', 'ffitho_0.970'), 1 - a('R', 'ffitho_0.970')
AI = AN['V_idealised_stage1_at_3pct']


def fig():
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.7), dpi=200)
    b = [2.0, 3.0, 3.5]
    cR, cV = '#1f6fb4', '#d0611a'
    p = ax[0]
    for g, c, lab in (('R', cR, 'reference R'), ('V', cV, 'VELO V')):
        p.plot(b, [(a(g, f'rhoho_{e}') - 1) * 100 for e in EPS], 'o-', color=c, ms=3.5, lw=1.2, label=lab)
    p.plot([3.0], [1.0], 'v', color='#2a9d5c', ms=5); p.plot([2.0], [0.5], 'v', color='#2a9d5c', ms=5)
    p.annotate('C1', (3.0, 1.0), xytext=(4, 0), textcoords='offset points', fontsize=6, color='#2a9d5c')
    p.annotate('C4', (2.0, 0.5), xytext=(4, 0), textcoords='offset points', fontsize=6, color='#2a9d5c')
    p.set_xlabel('stage-1 loss budget (%)', fontsize=7); p.set_ylabel('held-out cost (%)', fontsize=7)
    p.set_title('(a) cost, x = 0', fontsize=7.5, loc='left'); p.tick_params(labelsize=6); p.legend(fontsize=5.8, frameon=False)
    p = ax[1]
    for g, c in (('R', cR), ('V', cV)):
        p.plot(b, [a(g, f'ffitho_{e}') for e in EPS], 'o-', color=c, ms=3.5, lw=1.2)
    p.axhline(AI['ffit_idealised'], color=cV, lw=0.8, ls=':')
    p.text(2.05, AI['ffit_idealised'] - 0.07, 'V idealised (pre-run)', fontsize=5.5, color=cV)
    p.set_ylim(0, 1); p.set_xlabel('stage-1 loss budget (%)', fontsize=7); p.set_ylabel(r'$f_\mathrm{fit}$ (held-out)', fontsize=7)
    p.set_title('(b) fraction sent to the full fit', fontsize=7.5, loc='left'); p.tick_params(labelsize=6)
    p = ax[2]
    for g, c in (('R', cR), ('V', cV)):
        p.plot(XG, [(a(g, 'rhoho_0.970', x=x) - 1) * 100 for x in XG], 'o-', color=c, ms=3.5, lw=1.2)
    p.axhline(1.0, color='#2a9d5c', lw=0.8, ls='--'); p.text(5, 1.04, 'D1 margin', fontsize=5.5, color='#2a9d5c')
    p.set_xlabel('overlay strength x (toy)', fontsize=7); p.set_ylabel('held-out cost at 3% (%)', fontsize=7)
    p.set_title('(c) cost under the overlay', fontsize=7.5, loc='left'); p.tick_params(labelsize=6)
    fig.tight_layout()
    bb = io.BytesIO(); fig.savefig(bb, format='png'); plt.close(fig); bb.seek(0)
    return bb


OUT = os.path.join(_DIR, 'ALP-ttbar_Toy-MC_v4.0_Post-Registration_Two-Stage-Discriminator-at-3pct-Loss-Budget-'
                   f'in-Simplified-Run3-LHCb-VELO-Geometry_Results_{DATE}.pdf')
doc = SimpleDocTemplate(OUT, pagesize=A4, leftMargin=20*mm, rightMargin=20*mm, topMargin=18*mm, bottomMargin=18*mm,
                        title='ALP-ttbar Toy MC v4.0 Post-Registration', author=AUTHOR)
S = []
S.append(P("ALP → e<super>+</super>e<super>−</super> Toy MC v4.0 — Post-Registration", sTitle))
S.append(P("Two-Stage Discriminator at a 3% Loss Budget in a Simplified Run 3 LHCb VELO Upgrade I Material Geometry — Results", sSubMain))
S.append(P(f"{AUTHOR} (Independent Researcher, Auckland, New Zealand)&nbsp;&nbsp;|&nbsp;&nbsp;DOI: {POST_DOI}"
           f"&nbsp;&nbsp;|&nbsp;&nbsp;{DATE}<br/>Pre-registration: DOI {PRE_DOI}&nbsp;&nbsp;|&nbsp;&nbsp;Predecessor: v3.7 "
           f"post-registration, DOI {V37_POST}", sSub))
S.append(HRFlowable(width="100%", thickness=0.5, color=GREY)); S.append(Spacer(1, 4*mm))

# 1
S.append(P("1. Abstract", sH1))
S.append(P(
    f"v4.0 replaced the material bands of the toy's fixed-η line of flight with a simplified Run 3 LHCb VELO Upgrade I "
    f"geometry (RF foil and twelve pixel modules, z = 10–180 mm; [V1, V4–V6, P1]) and compared it, on the same new seeds, with the published "
    f"reference geometry, under the same toy response rules [I1]. The registered run (one attempt, started after the "
    f"pre-registration record was published) passed all three gates. <b>Registered verdict: SUPPORTED</b> — all four Core "
    f"predictions were confirmed. In the VELO geometry, with the stage-1 threshold set on an independent calibration seed "
    f"(arm M, x = 0), the 3% loss budget retained {a('V', 'eps1ho_0.970') * 100:.2f}% of the signal and increased the toy "
    f"upper-limit (UL) proxy by {pc(a('V', 'rhoho_0.970'))} relative to the full tag alone; the 2% budget increased it by "
    f"{pc(a('V', 'rhoho_0.980'))}, inside the 0.5% margin by {(1.005 - a('V', 'rhoho_0.980')) * 100:.2f} percentage points."))
S.append(P(
    f"The registered verdict concerns the cost; the benefit changed more. Stage 1 avoided the full fit for "
    f"{saveV * 100:.1f}% of the conversion candidates in the VELO geometry, against {saveR * 100:.1f}% in the reference "
    f"geometry on the same seeds. Of the Secondary and Diagnostic predictions, six were confirmed and two refuted: (S6) "
    f"in the VELO geometry the position-only score used as the final tag gave a mean UL proxy "
    f"{(1 - a('V', 'R_UL')) * 100:.1f}% lower than the full tag, instead of higher; (D1) at the strongest toy overlay "
    f"(x = 400) the 3% held-out cost reached {pc(a('V', 'rhoho_0.970', x=400))}, above the 1% diagnostic margin. These "
    f"observations motivate, post hoc, a direct comparison of the position-only tag, the full tag and the two-stage method "
    f"at fixed material layout (Section 9). This is a toy Monte Carlo study motivated by [E1], not a detector simulation; it uses NumPy, SciPy and ReportLab [E5–E7].", sBody))

# 2
S.append(P("2. Execution and Integrity", sH1))
for t in [
    f"• <b>Order.</b> The pre-registration (DOI {PRE_DOI}, PDF SHA-256 {PRE_SHA[:16]}…) was published on Zenodo on "
    f"2026-12-12 and the record page was seen published before the run. The registered runner was started once, at "
    f"{START}, and completed in {RES['runtime_s']:.0f} s. There was no other attempt.",
    f"• <b>Identity with the published archive.</b> Immediately before the run, every code and data file of the published "
    f"ZIP (MD5 {ZIP_MD5}) was compared byte by byte with the run directory: no difference. Runner MD5 {RUNNER_MD5}.",
    f"• <b>Gates.</b> G0 PASS: geometry identity in the parent and in every worker; "
    f"{GATES['g0']['n_rows']} published v3.7 rows reproduced, {GATES['g0']['n_mismatches']} mismatches, maximum relative "
    f"deviation {GATES['g0']['max_rel_deviation']:g}. G1 PASS for both geometries (every result from a worker holding "
    f"exactly the intended geometry; maximum excess over the bound {ULf}/(1 − {ell}) "
    f"{max(GATES['g1'][g]['max_bound_excess'] for g in 'RV'):.1e}). G2 PASS: worst ceiling fraction "
    f"{GATES['g2']['worst_fraction']:.2f}.",
    "• <b>No new simulation for this document.</b> All numbers below are read from the registered outputs; the "
    "post hoc quantities in Sections 6 and 9 are further summaries of the same per-seed file. A check run from a fresh "
    "copy of the archive was not performed for v4.0; the run is deterministic in its seeds and can be repeated with the "
    "published runner.",
]:
    S.append(P(t, sBullet))

# 3
S.append(P("3. Prediction Scorecard", sH1))
rows = []
for pid in ('C1', 'C2', 'C3', 'C4', 'S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'D1', 'D2'):
    p = PRED[pid]; v = p['value']
    vs = (f"{v[0]:.4f} vs {v[1]:.4f}" if isinstance(v, list) else (f"{v:.3g}" if abs(v) < 1e-3 else f"{v:.5f}"))
    st = p['status']
    rows.append([P(pid, sTDB), P(p['criterion'], sTDL), P(vs, sTD),
                 P(f"<b>{st}</b>" if st == 'REFUTED' else st, sTD)])
S.append(table(H(["ID", "Criterion (arm M; means over seeds 250–299)", "Value", "Status"]), rows,
               [12*mm, 98*mm, 34*mm, 26*mm]))
S.append(P(f"Pre-registration practice as in [R1]. Gates G0, G1, G2: PASS. Overall verdict: <b>{RES['overall_verdict']}</b> (Core C1–C4 all confirmed). "
           f"Values as written by the registered runner (v40_prereg_prediction_scorecard.csv, MD5 "
           f"{MD5['v40_prereg_prediction_scorecard.csv']}).", sCap))

# 4
S.append(P("4. Results of the Registered Run", sH1))
rows = []
for g in ('R', 'V'):
    for e, lab in zip(EPS, ('2%', '3%', '3.5%')):
        rows.append([P('R (reference)' if g == 'R' else 'V (VELO)', sTD), P(lab, sTD),
                     P(pc(a(g, f'rho_{e}'), 3), sTD), P(pc(a(g, f'rhoho_{e}'), 3), sTD),
                     P(f"{a(g, f'ffitho_{e}'):.3f}", sTD), P(f"{a(g, f'eps1ho_{e}') * 100:.2f}%", sTD),
                     P(f"{a(g, f'ellho_{e}') * 100:.3f}%", sTD), P(f"{a(g, f'inband_lostho_{e}') * 100:.1f}%", sTD)])
S.append(table(H(["Geometry", "Budget", "cost, in-sample", "cost, held-out", f"{ffho}", f"{e1ho}", f"{ell}<super>ho</super>",
                  "in-band share of lost (ho)"]), rows, [24*mm, 16*mm, 22*mm, 22*mm, 17*mm, 20*mm, 19*mm, 30*mm]))
S.append(P(f"Table 1. Arm M, x = 0, means over seeds 250–299 (calibration 300–349). Cost = {UL2}/{ULf} − 1. "
           f"{ffho}: fraction of base conversions sent to the full fit (a toy cost proxy, not a CPU time).", sCap))
S.append(RLImage(fig(), width=170*mm, height=170*mm * 2.7 / 7.4))
S.append(P("Figure 1. (a) Held-out cost against the stage-1 loss budget with the C1 and C4 margins. (b) Fraction of "
           "conversions sent to the full fit; the dotted line is the idealised pre-run expectation for V (analytic, "
           "perfect resolution). (c) Held-out cost at the 3% budget against the toy overlay strength x, with the D1 "
           "margin. Arm M; R in blue, V in orange.", sCap))
S.append(P(
    f"<b>Seed-level spread.</b> In V, the 3% held-out cost ranged from {pc(rho97V.min())} to {pc(rho97V.max())} "
    f"(no seed above 1%); the 2% held-out cost from {pc(rho98V.min())} to {pc(rho98V.max())}, with "
    f"{(rho98V > 1.005).sum()} of 50 seeds above the 0.5% margin although the mean is below it. The achieved retention at "
    f"3% ranged from {eps97V.min() * 100:.2f}% to {eps97V.max() * 100:.2f}% ({(eps97V < 0.965).sum()} of 50 seeds below "
    f"96.5%), against {eps97R.min() * 100:.2f}–{eps97R.max() * 100:.2f}% in R; the wider range follows the smaller V "
    f"signal sample. The reference geometry replicated v3.7 [I2]: held-out 3% cost {pc(a('R', 'rhoho_0.970'), 4)} "
    f"(v3.7: {pc(R_HO97_37, 4)}), {ffho} = {a('R', 'ffitho_0.970'):.3f} (v3.7: {F_HO97_37:.3f})."))

# 5
S.append(P("5. Interpretation of the Registered Predictions", sH1))
for t in [
    f"<b>C1, C4 (cost).</b> Both held. The removed share of the full-tag selection was {a('V', 'ellho_0.970') * 100:.2f}% "
    f"at 3% and {a('V', 'ellho_0.980') * 100:.2f}% at 2% — far below the budgets, so stage 1 still cut mostly signal the "
    f"full tag rejected anyway, but more than ten times as much as in R. Because the cost changes little between 2% and 3.5% "
    f"in V ({pc(a('V', 'rhoho_0.980'))}, {pc(a('V', 'rhoho_0.970'))}, {pc(a('V', 'rhoho_0.965'))}), most of it is "
    f"already present at the smallest budget tested. C4 passed by a narrow margin and failed on 12 of 50 individual seeds.",
    f"<b>C2, D2 (retention).</b> The held-out threshold transferred: mean retention {a('V', 'eps1ho_0.970') * 100:.2f}% "
    f"at the 3% budget, maximum deviation from any target {PRED['D2']['value'] * 100:.3f} percentage points.",
    f"<b>C3 (benefit).</b> Confirmed, and larger than expected: {ffho} = {a('V', 'ffitho_0.970'):.3f} against "
    f"{a('R', 'ffitho_0.970'):.3f} in R and {AI['ffit_idealised']:.2f} in the idealised pre-run picture. In V about "
    f"{AN['V']['signal_in_band_fraction_flat'] * 100:.0f}% of a flat signal lies inside a band, so a 3% stage-1 cut can "
    f"only remove the densest band cores, and most conversions survive it.",
    f"<b>S3, S4, S5.</b> In V, {a('V', 'inband_lostho_0.970') * 100:.1f}% of the lost signal is in-band at 3%; the cost "
    f"rises from 3% to 3.5% in-sample, but only by {(a('V', 'rho_0.965') - a('V', 'rho_0.970')) * 100:.3f} percentage "
    f"points; held-out and in-sample costs agree to {abs(PRED['S5']['value']):.1e}.",
    f"<b>S6 (refuted).</b> The prediction expected the position term alone to lose more against the full tag in V. "
    f"Instead {ULp}/{ULf} = {a('V', 'R_UL'):.3f} in V ({(rulV < 1).sum()} of 50 seeds below 1) against "
    f"{a('R', 'R_UL'):.3f} in R. The proxy max(3, 2√B)/S equals 3/S whenever the selected "
    f"background of a seed is B ≤ 2.25. At x = 0 this holds for the position-only scan on every seed and for the full "
    f"tag on {(BfV_s <= 2.25).sum()} of 50 seeds (mean B = {BfV:.2f}), so the x = 0 difference mainly reflects signal "
    f"efficiency: the position-only scan kept {SpV:.0f} weighted signal against {SfV:.0f} for the full tag (a 3/S-only "
    f"ratio of {Ssig0:.3f}). At x = 400 the position-only scan leaves B &gt; 2.25 on {(Bp400 > 2.25).sum()} of 50 "
    f"seeds: of its {(a('V', 'R_UL', x=400) - 1) * 100:.1f}% deficit, {(Ssig400 - 1) * 100:.1f}% would remain if only "
    f"the signal efficiencies differed, so background contributes there. "
    f"The result depends on the arm: with the fit term of arm T the ratio is {a('V', 'R_UL', arm='T'):.3f} in V, and "
    f"in arm M it varies with the overlay (Section 6).",
    f"<b>D1 (refuted).</b> In V the 3% held-out cost grows monotonically with the toy overlay, from "
    f"{pc(a('V', 'rhoho_0.970'))} at x = 0 to {pc(a('V', 'rhoho_0.970', x=400))} at x = 400; in R it stays below "
    f"{max((a('R', 'rhoho_0.970', x=x) - 1) * 100 for x in XG):.2f}%. The overlay is an uncalibrated toy label, so this "
    f"marks a sensitivity to resolution and fit-term noise, not a pile-up threshold of any real detector.",
]:
    S.append(P(t, sBody))

# 6
S.append(P("6. Descriptive Observations (Post Hoc)", sH1))
rows = [[P(str(x), sTD)] + [P(f"{a(g, 'R_UL', x=x):.3f}", sTD) for g in ('R', 'V')] +
        [P(f"{a(g, 'ffitho_0.970', x=x):.3f}", sTD) for g in ('R', 'V')] +
        [P(pc(a(g, 'rhoho_0.970', x=x)), sTD) for g in ('R', 'V')] for x in XG]
S.append(table(H(["x", f"{ULp}/{ULf} R", f"{ULp}/{ULf} V", f"{ffho} R", f"{ffho} V", "cost 3% ho R", "cost 3% ho V"]),
               rows, [14*mm, 26*mm, 26*mm, 24*mm, 24*mm, 28*mm, 28*mm]))
S.append(P("Table 2. Arm M, means over seeds 250–299. Only S6 (x = 0) and D1 (x = 400) were registered at these settings.", sCap))
S.append(P(
    f"In V the position-only advantage holds at x ≤ 50 and x = 200 but not at x = 100 ({a('V', 'R_UL', x=100):.3f}) or "
    f"x = 400 ({a('V', 'R_UL', x=400):.3f}); the ordering is therefore not stable across the overlay settings and needs "
    f"its own test. Arm M0 (fit term without overlay noise) gives the same x = 0 values as arm M; arm T gives a "
    f"held-out 3% cost of {pc(a('V', 'rhoho_0.970', arm='T'))} and {ffho} = {a('V', 'ffitho_0.970', arm='T'):.3f} in V."))

# 7
S.append(P("7. Conclusion", sH1))
S.append(P(
    f"In this toy, the 3% stage-1 operating point of the two-stage discriminator carries over to a simplified Run 3 LHCb "
    f"VELO geometry in cost and in retention: with a held-out threshold the UL proxy rises by {pc(a('V', 'rhoho_0.970'))} "
    f"and {a('V', 'eps1ho_0.970') * 100:.2f}% of the signal is kept. It does not carry over in benefit: stage 1 avoids "
    f"the full fit for {saveV * 100:.1f}% of conversion candidates instead of {saveR * 100:.1f}%. The registered verdict "
    f"is SUPPORTED because every Core prediction held; the practical case for the two-stage method in closely packed "
    f"material is weaker than in the reference geometry, and the cost becomes sensitive to the toy overlay.", sGreen))

# 8
S.append(P("8. Possible Implications (Post Hoc; Not Registered Results)", sH1))
S.append(P(
    f"In the simplified VELO toy at x = 0, the two-stage method at the 3% target signal-loss budget retained "
    f"{a('V', 'eps1ho_0.970') * 100:.2f}% of the signal and increased the toy UL proxy by "
    f"{(a('V', 'rhoho_0.970') - 1) * 100:.2f}% relative to the full tag alone. Stage 1 avoided full fits for "
    f"{saveV * 100:.1f}% of conversion candidates, compared with {saveR * 100:.1f}% in the reference toy. At the strongest "
    f"tested toy overlay (x = 400), the UL-proxy increase reached {(a('V', 'rhoho_0.970', x=400) - 1) * 100:.2f}%, "
    f"exceeding the preregistered 1% diagnostic margin. When used as the final tag at x = 0, the position-only score "
    f"yielded a mean UL proxy about {(1 - a('V', 'R_UL')) * 100:.1f}% lower than the full tag in the VELO toy. This "
    f"observation motivates a direct test of the position-only tag as a potentially simpler option.", sBox))
S.append(P("8.1 Qualifications", sH2))
for t in [
    "• <b>The full tag remains the reference.</b> The position-only advantage was not predicted; it appears in arm M at "
    f"x ≤ 50 and x = 200, reverses at x = 100 and x = 400, and is absent in arm T ({ULp}/{ULf} = "
    f"{a('V', 'R_UL', arm='T'):.3f}). It is a lead for a test, not a finding.",
    f"• <b>Signal efficiency and background.</b> The UL proxy max(3, 2√B)/S equals 3/S when B ≤ 2.25 in a seed. The "
    f"x = 0 differences mainly reflect signal efficiency (in V, B &gt; 2.25 for the full tag on only "
    f"{(BfV_s > 2.25).sum()} of 50 seeds and never for the position-only scan); under some overlay settings the "
    f"background also contributes: at x = 400 the position-only UL proxy was "
    f"{(a('V', 'R_UL', x=400) - 1) * 100:.1f}% higher than the full tag's; with the background term held fixed and only "
    f"the signal-efficiency difference taken into account, it would be {(Ssig400 - 1) * 100:.1f}% higher. A comparison with more background left after the "
    f"selection could order the tags differently.",
    "• <b>Where the cost comes from (hypothesis).</b> What the report establishes is that in V the held-out cost is "
    "similar at 2%, 3% and 3.5%. That the cost arises from any stage-1 cut inside closely spaced bands, rather than from "
    "the budget itself, and that budgets below 2% would behave the same way, are hypotheses that v4.0 did not test.",
    "• <b>Why the fit term may be unfavourable among closely spaced bands (hypothesis).</b> Δχ²<sub>L</sub> is the "
    "square of the distance d<sub>z</sub> to the nearest generator band in units of the vertex resolution, with the toy's "
    "fixed-seed noise added; between adjacent module centres 12.5 mm apart d<sub>z</sub> is at most 6.25 mm (it can be larger at the "
    "ends of the array, e.g. 7.5 mm at z = 170 mm beyond the last module at 162.5 mm), which limits how much "
    "the term can separate signal from conversions. Whether this explains the ordering, and whether any of it survives "
    "a realistic pile-up and vertex resolution, are open questions for later tests.",
    "• <b>Relevance to real searches.</b> Displaced-vertex searches at LHCb must control material interactions in the "
    "VELO. The LHCb displaced A′ → μ<super>+</super>μ<super>−</super> search [L1] used a three-dimensional VELO "
    "material map built from secondary hadronic interactions [V3] to reject photon-conversion background, following "
    "earlier proposals [L2]; this is the real-detector precedent for the material tag studied here. The "
    "present toy says nothing about their performance; it only identifies which comparisons are worth making in a "
    "more realistic setting.",
]:
    S.append(P(t, sBullet))
S.append(P("8.2 Economic Perspective (Computing Cost)", sH2))
S.append(P(
    f"In a model with constant per-candidate costs c<sub>fit</sub> (full vertex fit) and c<sub>pos</sub> — the "
    f"<b>additional</b> cost of stage 1, excluding computation that the full tag also needs (the full tag uses the "
    f"position term too) — the two-stage method costs c<sub>pos</sub> + f<sub>fit</sub>·c<sub>fit</sub> per candidate against "
    f"c<sub>fit</sub> for the full tag alone, so it saves computation only when c<sub>pos</sub>/c<sub>fit</sub> &lt; "
    f"1 − f<sub>fit</sub>, and the largest possible saving is 1 − f<sub>fit</sub> of the full-fit cost. With the "
    f"held-out values at the 3% budget this break-even ratio is {saveR:.3f} in the reference geometry but "
    f"{saveV:.3f} in the VELO geometry: even a free stage-1 score would cut the full-fit cost by at most "
    f"{saveV * 100:.0f}% there, against {saveR * 100:.0f}% before. With the current stage-1 score, the economic case for the "
    f"two-stage method therefore weakens strongly with closely packed material, while its sensitivity cost is small but not zero."))
rows = [[P(lab, sTDL), P(r, sTD), P(v, sTD)] for lab, r, v in [
    ["Fraction sent to the full fit, f<sub>fit</sub><super>ho</super>(0.97)", f"{a('R', 'ffitho_0.970'):.3f}", f"{a('V', 'ffitho_0.970'):.3f}"],
    ["Break-even ratio c<sub>pos</sub>/c<sub>fit</sub> = 1 − f<sub>fit</sub>", f"{saveR:.3f}", f"{saveV:.3f}"],
    ["Maximum full-fit saving (free stage 1)", f"{saveR * 100:.1f}%", f"{saveV * 100:.1f}%"],
    ["Saving if c<sub>pos</sub>/c<sub>fit</sub> = 0.05 (illustrative)", f"{(saveR - 0.05) * 100:.1f}%", f"{(saveV - 0.05) * 100:.1f}%"],
    ["Sensitivity cost at 3% (held-out)", pc(a('R', 'rhoho_0.970'), 3), pc(a('V', 'rhoho_0.970'), 3)],
    [f"Position-only as final tag: {ULp}/{ULf} − 1 (tag without the full fit)", pc(a('R', 'R_UL'), 1), pc(a('V', 'R_UL'), 1)],
]]
S.append(table(H(["Quantity (arm M, x = 0)", "R", "V"]), rows, [100*mm, 35*mm, 35*mm]))
S.append(P("Table 3. Cost model with constant per-candidate costs; no cost ratio was measured. c<sub>pos</sub>/c<sub>fit</sub> "
           "= 0.05 is an illustration only. Position-only row: the full fit used for the tag could be omitted; "
           "whether total processing time falls, and by how much, is a measurement planned in §9.1.", sCap))
S.append(P(
    f"<b>Could the economics improve?</b> With the current stage-1 score the room for saving at the 3% operating point is "
    f"limited; any net gain from a different tag or a new stage-1 score must be verified by processing-time "
    f"measurements. Three possibilities: (i) If the "
    f"position-only tag held its x = 0 behaviour, the full fit used for the tag could possibly be omitted "
    f"(the total processing-time saving is to be measured, §9.1), at a sensitivity change of {pc(a('V', 'R_UL'), 1)} in this arm — but it costs "
    f"{pc(a('V', 'R_UL', x=400), 0)} at x = 400 and {pc(a('V', 'R_UL', arm='T'), 0)} in arm T, so the gain depends on "
    f"conditions that v4.1 must map. (ii) A stage-1 criterion that also uses cheap kinematic information (for example the "
    f"pair opening angle, which separates conversions from ALP decays in the toy) could cut more conversions than "
    f"position alone. (iii) In a real trigger the relevant budget is time per event at the full input rate — LHCb "
    f"runs its first software trigger level on GPUs at the 30 MHz collision rate [L3] — so f<sub>fit</sub> must be "
    f"translated into measured processing time before any economic statement is made. None of these was tested here."))

# 9
S.append(P("9. Future Directions", sH1))
S.append(P("Plan only: criteria, margins and validation procedures are fixed in each study's own pre-registration.", sBox))
S.append(P("9.1 Recommended Design for v4.1: Position-Only, Full and Two-Stage Tags at Fixed Layout", sH2))
for t in [
    "• <b>Question.</b> With the v4.0 VELO layout fixed, which of the position-only tag (P), the full tag (F) and the "
    "two-stage method (TS, held-out threshold at ε* = 0.98 and 0.97) gives the best toy UL proxy, and at what "
    "computing cost, across the overlay settings? F remains the reference in every comparison.",
    "• <b>One mechanism factor.</b> The longitudinal fit term in three variants on the same events: as in v4.0; removed; "
    "and with the band distance d<sub>z</sub> entering it capped at 6.25 mm (half the module spacing). This tests whether Δχ²<sub>L</sub> accounts for the "
    "P–F ordering, without changing anything else.",
    "• <b>Statistics.</b> The V signal sample is small (about 690 weighted signal in the full-tag selection per seed), and "
    "the P–F ordering changed sign between overlay settings. Use 100 new evaluation seeds with independent calibration "
    "seeds, and fix the seed ranges in advance; keep the generator sample sizes so that the code path and G0 are unchanged.",
    "• <b>Metrics.</b> Signal retention, conversion rejection, selected background and signal separately (because the "
    "UL proxy reduces to 3/S when the per-seed B ≤ 2.25), the toy UL proxy, f<sub>fit</sub>, and measured processing time per candidate "
    "for λ<sub>pos</sub> and for the full fit (median of repeated timings on stated hardware), including the "
    "reconstruction needed to obtain each tag's inputs.",
    "• <b>Pre-specified readings.</b> For example: P better than F at x = 0 in arm M (replication of the S6 observation); "
    "the P–F gap closes when Δχ²<sub>L</sub> is removed or capped (mechanism); the intervals between tested overlay "
    "settings in which the ordering changes (descriptive; in v4.0 it changed between x = 50 and 100, 100 and 200, and "
    "200 and 400); TS cost below 1% at every x ≤ 200 (robustness). Margins are fixed from v4.0 values before "
    "any new seed is run.",
    "• <b>Gates</b> as in v4.0: reproduction of the published v4.0 rows through the same code path, worker-side "
    "geometry checks under spawn, and the ceiling criterion.",
]:
    S.append(P(t, sBullet))
S.append(P("9.2 Later Steps, One Change at a Time", sH2))
for t in [
    "• <b>v4.2 — VELO-like response.</b> Vertex resolution and the nearly field-free VELO region, separately; then an η "
    "scan (for example η = 3 and 4, where the line crosses more modules and the foil at larger z).",
    "• <b>Three-dimensional material model.</b> Foil corrugation, the two halves and azimuth, with lost signal per "
    "component (foil, modules), as planned in v3.7 §8.1 [I3].",
    "• <b>Stage-1 criterion with cheap kinematics.</b> If v4.1 confirms that position alone saves little in V, a stage-1 "
    "score adding the opening angle or other quantities available before the full fit, pre-registered separately.",
    "• <b>v4.x — MadGraph5_aMC@NLO + Pythia 8.</b> tt̄ + ALP signal generation [G1–G3] with an ALP model [G2, P2], on a "
    "fixed geometry; Delphes [G4] and Geant4 [G5] later and separately.",
    "• <b>Material and timing programme (v4.x–v5.0).</b> X/X<sub>0</sub> scans from the Run 3 VELO [V1, V2] to LHCb "
    "Upgrade II scenarios [E12–E14] and FCC-ee vertex detectors [F1, F3, F4, F7]; timing as an effective overlay "
    "strength at LHCb and as time-of-flight at FCC-ee [F5], in the context of the 2026 European Strategy update [F6].",
    "• <b>Later.</b> A measured cost model replacing the constant-cost model of §8.2, and a dimuon control channel.",
]:
    S.append(P(t, sBullet))

# 10
S.append(P("10. Interpretive Limits", sH1))
for t in [
    "• One-dimensional line-of-flight geometry at a single η with azimuth averaged; resolutions, the 3.8 T field and the "
    "generator are those of the earlier toy; the applied resolution and fit term follow the band layout (pre-registration §2.1).",
    "• The UL proxy is not an analysis sensitivity (compare CLs [E3] and asymptotic likelihood methods [E4]); at x = 0 the selected "
    "background is mostly below the 3/S threshold (B ≤ 2.25), so costs there mainly reflect signal efficiency, while "
    "background contributes under some overlay settings. f<sub>fit</sub> is not a CPU time. The overlay x is an uncalibrated toy label.",
    "• Nothing here is calibrated to LHCb or any other detector.",
]:
    S.append(P(t, sBullet))

# 11
S.append(P("11. Archived Files", sH1))
md = [(f, MD5[f]) for f in ('v40_prereg_results.json', 'v40_prereg_per_seed.csv', 'v40_prereg_prediction_scorecard.csv')]
md += [('run_v40_prereg.py', RUNNER_MD5)]
S.append(table(H(["File", "MD5"]), [[P(f, sTDL), P(m, sTDL)] for f, m in md], [80*mm, 90*mm]))
S.append(P("Also archived: registered_run.log, registered_run_start_utc.txt, generate_v40_postreg.py, and the unchanged "
           "pre-registration code (runner, geometry module, analytic expectation, earlier runners and reference data, "
           "frozen/).", sCap))

# 12
S.append(P("12. DOI Chain", sH1))
chain = [("<b>v4.0 post-reg</b>", POST_DOI, "Simplified Run 3 LHCb VELO geometry — results (SUPPORTED) (this document)"),
         ("v4.0 prereg", PRE_DOI, "Two-Stage Discriminator at a 3% Loss Budget in a Simplified Run 3 LHCb VELO Geometry"),
         ("v3.7 post-reg", V37_POST, "Fine Loss-Budget Scan and Held-Out Threshold Calibration — results (SUPPORTED)"),
         ("v3.7 prereg", V37_PRE, "Fine Loss-Budget Scan Between 3% and 5% and Held-Out Threshold Calibration"),
         ("v3.6 post-reg", V36_POST, "Loss-Budget Scan and Location of the Removed Signal — results (SUPPORTED)")]
S.append(P("Earlier versions: see [I3], [I4] and the DOI chains of the v3.1 and v3.4 records.", sCap))
S.append(table(H(["Version", "DOI", "Description"]), [[P(x, sTDB if x.startswith('<b>') else sTD), P(y, sTD), P(z, sTDL)]
                                                       for x, y, z in chain], [28*mm, 50*mm, 92*mm]))

# 13
REFS = ["[E1] J. Alimena et al., arXiv:2610.38932 [hep-ph] (2026).",
        "[E3] A. L. Read, Presentation of search results: the CLs technique, J. Phys. G 28 (2002) 2693.",
        "[E4] G. Cowan, K. Cranmer, E. Gross, O. Vitells, Asymptotic formulae for likelihood-based tests of new physics, "
        "Eur. Phys. J. C 71 (2011) 1554, arXiv:1007.1727.",
        "[E5] NumPy, numpy.org. [E6] ReportLab, reportlab.com. [E7] SciPy, scipy.org.",
        "[E12] LHCb Collaboration, LHCb Upgrade II Scoping Document, CERN-LHCC-2024-010, LHCB-TDR-026 (2025), "
        "https://doi.org/10.17181/CERN.2RXP.HDK0.",
        "[E13] LHCb Collaboration, Technology developments for LHCb Upgrade II, LHCb-PUB-2025-002, arXiv:2504.03088 (2025).",
        "[E14] N. Harnew for the LHCb Collaboration, LHCb Upgrade II: status and physics prospects, LHCb-PROC-2026-002, "
        "arXiv:2611.35278 (2026).",
        "[V1] LHCb Collaboration, The LHCb Upgrade I, JINST 19 (2024) P05065, arXiv:2305.10515.",
        "[V2] D. Friday, on behalf of LHCb, The LHCb VELO detector: Design, operation and first results, "
        "Nucl. Instrum. Meth. A 1070 (2025) 170028, https://doi.org/10.1016/j.nima.2024.170028.",
        "[V3] M. Alexander et al., Mapping the material in the LHCb vertex locator using secondary hadronic interactions, "
        "JINST 13 (2018) P06008, arXiv:1803.07466.",
        "[V4] LHCb Collaboration, VELO Upgrade Module Nomenclature, LHCb-PUB-2019-008.",
        "[V5] LHCb VELO Upgrade group, The LHCb VELO Upgrade Module Construction, LHCb-DP-2024-001, arXiv:2404.13615.",
        "[V6] K. Hennessy, LHCb VELO Upgrade, arXiv:1604.05045.",
        "[L1] LHCb Collaboration, Search for A′ → μ<super>+</super>μ<super>−</super> decays, Phys. Rev. Lett. 124 (2020) "
        "041801, arXiv:1910.06926.",
        "[L2] P. Ilten, Y. Soreq, J. Thaler, M. Williams, W. Xue, Proposed inclusive dark photon search at LHCb, Phys. Rev. "
        "Lett. 116 (2016) 251803, arXiv:1603.08926.",
        "[L3] R. Aaij et al., Allen: a high-level trigger on GPUs for LHCb, Comput. Softw. Big Sci. 4 (2020) 7, "
        "https://doi.org/10.1007/s41781-020-00039-7, arXiv:1912.09161.",
        "[P1] Particle Data Group, Review of Particle Physics, Atomic and Nuclear Properties of Materials (Si, Al), pdg.lbl.gov.",
        "[P2] M. Bauer, M. Neubert, A. Thamm, Collider probes of axion-like particles, JHEP 12 (2017) 044, arXiv:1708.00443.",
        "[F1] FCC Collaboration, Future Circular Collider Feasibility Study Report, Volume 1, arXiv:2505.00272 (2025).",
        "[F3] A. Ilg, F. Palla, Design, performance and future prospects of vertex detectors at the FCC-ee, arXiv:2506.02675 (2025).",
        "[F4] A. Ilg, A. Macchiolo, F. Palla, The vertexing challenge at FCC-ee, arXiv:2502.04071 (2025).",
        "[F5] R. Aleksan, E. Perez, G. Polesello, N. Valle, Timing-based mass measurement of exotic long-lived particles at "
        "the FCC-ee, arXiv:2406.05102 (2024).",
        "[F6] CERN Council, Resolution on the 2026 update of the European Strategy for Particle Physics (22 May 2026); "
        "European Strategy Group, CERN-ESU-2025-002 (Dec. 2025), https://cds.cern.ch/record/2950671.",
        "[F7] The IDEA detector concept for FCC-ee, arXiv:2502.21223 (2025).",
        "[G1] J. Alwall et al., JHEP 07 (2014) 079, arXiv:1405.0301. [G2] I. Brivio et al., ALPs effective field theory and "
        "collider signatures, Eur. Phys. J. C 77 (2017) 572, arXiv:1701.05379.",
        "[G3] C. Bierlich et al., A comprehensive guide to the physics and usage of PYTHIA 8.3, SciPost Phys. Codebases 8 "
        "(2022), arXiv:2203.11601.",
        "[G4] J. de Favereau et al., DELPHES 3, JHEP 02 (2014) 057, arXiv:1307.6346. [G5] S. Agostinelli et al., GEANT4 – a "
        "simulation toolkit, Nucl. Instrum. Meth. A 506 (2003) 250.",
        "[R1] B. A. Nosek, C. R. Ebersole, A. C. DeHaven, D. T. Mellor, The preregistration revolution, Proc. Natl. Acad. "
        "Sci. USA 115 (2018) 2600.",
        f"[I1] {AUTHOR}, v4.0 pre-registration, DOI: {PRE_DOI}.",
        f"[I2] {AUTHOR}, v3.7 post-registration, DOI: {V37_POST}.",
        f"[I3] {AUTHOR}, v3.7 pre-registration, DOI: {V37_PRE}.",
        f"[I4] {AUTHOR}, v3.6 post-registration, DOI: {V36_POST}."]
S.append(KeepTogether([P("13. References", sH1), P(REFS[0])]))
for r in REFS[1:]:
    S.append(P(r))
S.append(Spacer(1, 5*mm)); S.append(HRFlowable(width="100%", thickness=0.5, color=GREY))
S.append(P(f"Registered outputs unchanged; no new simulation for this document. Post-registration DOI {POST_DOI}.", sFoot))
doc.build(S)
print(OUT)
