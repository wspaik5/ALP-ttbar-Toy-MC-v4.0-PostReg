#!/usr/bin/env python3
"""v4.0 analytic expectations -- geometry and generator distributions only; no seed is run.

Written before the freeze. Uses the band lists (reference and VELO), the generator's
analytic distributions (pT = 20 + Exp(80) GeV, eta = 2, L ~ Exp(p c tau / m)) and an
idealised perfect-resolution picture of stage 1. Nothing here is computed from a
simulated sample.
"""
import json
import numpy as np
from scipy import integrate
import velo_geom_v40 as G

ETA, M, CTAU, F = 2.0, 0.017, 1.0, 0.25
REF_GEN = [(230, 0.006, 1.5), (300, 0.020, 3.0), (450, 0.020, 3.0), (620, 0.020, 3.0), (820, 0.022, 3.5),
           (1100, 0.030, 4.5), (1500, 0.030, 5.0), (1900, 0.035, 5.5), (2300, 0.035, 6.0)]
REF_SERV = [(265, .005, 1.5), (375, .005, 1.5), (535, .005, 1.5), (720, .005, 1.5),
            (960, .008, 1.5), (1300, .008, 1.5), (1700, .008, 1.5), (2100, .008, 1.5)]
REF_TAG = sorted(REF_GEN + REF_SERV)
GEOM = dict(R=dict(gen=REF_GEN, tag=REF_TAG, z=(200.0, 2500.0)),
            V=dict(gen=G.VELO_BANDS, tag=G.VELO_BANDS, z=(G.VELO['z_lo'], G.VELO['z_hi'])))


def p_conv_total(gen):
    x = np.array([b[1] for b in gen]) * F / np.tanh(ETA)
    p = 1 - np.exp(-7 / 9 * x)
    surv = np.cumprod(np.r_[1, 1 - p[:-1]])
    return float((surv * p).sum())


def frac_in_z(a, b):
    """P(a < z_decay < b) for the frozen signal generator (analytic in pT)."""
    def f(pt):
        lam = pt * np.cosh(ETA) / M * CTAU * np.tanh(ETA)      # mean decay length along z [mm]
        return (np.exp(-a / lam) - np.exp(-b / lam)) * np.exp(-(pt - 20) / 80) / 80
    return integrate.quad(f, 20, 2000, limit=400)[0]


out = {}
for g, d in GEOM.items():
    lo, hi = d['z']
    width = sum(2 * b[2] for b in d['tag'])
    gen_x = np.array([b[1] for b in d['gen']])
    o = dict(z_range_mm=[lo, hi], n_gen_bands=len(d['gen']), n_tag_bands=len(d['tag']),
             signal_in_band_fraction_flat=width / (hi - lo),
             conversion_probability_per_photon=p_conv_total(d['gen']),
             expected_conversions_of_1p5M_photons=1.5e6 * p_conv_total(d['gen']),
             signal_fraction_in_fiducial=frac_in_z(lo, hi),
             expected_signal_in_fiducial_of_300k=3e5 * frac_in_z(lo, hi),
             band_share_of_conversions=(gen_x / gen_x.sum()).tolist())
    out[g] = o

# Idealised stage 1 in V (perfect resolution): lambda_pos is lowest where the conversion
# density c_d / (2 HW_d) is highest. Module bands: density 0.0545 /mm; foil: 0.0276 /mm.
v = G.VELO_BANDS
c = np.array([b[1] for b in v]); c = c / c.sum()
dens = c / np.array([2 * b[2] for b in v])
mod = slice(1, None)
sig_mod = sum(2 * b[2] for b in v[1:]) / 170.0
removed_share_of_module_signal = 0.03 / sig_mod
ffit_ideal = 1 - removed_share_of_module_signal * c[mod].sum()
out['V_idealised_stage1_at_3pct'] = dict(
    conversion_density_per_mm=dict(foil=float(dens[0]), module=float(dens[1])),
    signal_in_module_bands=sig_mod, share_of_module_band_signal_removed=removed_share_of_module_signal,
    ffit_idealised=float(ffit_ideal),
    note=('Perfect resolution, stage 1 removes the 3% of signal with the highest conversion density; '
          'a heuristic for the direction of C3 only (v3.7 measured f_fit_ho(0.97) = 0.110 in R).'))
out['V_geometry'] = G.summary()

with open('analytic_expectations_v40.json', 'w') as f:
    json.dump(out, f, indent=1, default=float)
for g in ('R', 'V'):
    o = out[g]
    print(f"{g}: z {o['z_range_mm']}, bands gen/tag {o['n_gen_bands']}/{o['n_tag_bands']}, "
          f"flat in-band signal {100 * o['signal_in_band_fraction_flat']:.2f}%, "
          f"P(conv)/photon {100 * o['conversion_probability_per_photon']:.3f}% "
          f"(~{o['expected_conversions_of_1p5M_photons']:.0f} of 1.5M), "
          f"signal in fiducial {100 * o['signal_fraction_in_fiducial']:.3f}% (~{o['expected_signal_in_fiducial_of_300k']:.0f} of 300k)")
s = out['V_idealised_stage1_at_3pct']
print(f"V idealised stage 1 at 3%: module-band signal {100 * s['signal_in_module_bands']:.2f}%, "
      f"removed share {100 * s['share_of_module_band_signal_removed']:.1f}%, f_fit ~ {s['ffit_idealised']:.2f}")
print(f"V foil share of conversions {100 * out['V']['band_share_of_conversions'][0]:.1f}%")
