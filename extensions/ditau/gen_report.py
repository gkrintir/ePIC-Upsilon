"""Plots and human-readable summaries of generator checks on independent optics."""
from bisect import bisect_right
from collections import Counter
import math
from pathlib import Path

import numpy as np

from .samples import SAMPLES
from .truth import CHANNELS


# These are presentation bins. Out-of-range and missing values are recorded.
MASS = tuple(np.linspace(9.4593, 9.4613, 51))
VISIBLE = tuple(np.linspace(0., 12., 49))
W = tuple(np.linspace(0., 120., 61))
Q2 = (0., *np.geomspace(1.e-10, 10., 45))
RESID = (0., *np.geomspace(1.e-10, 10., 45))
FLIGHT = tuple(np.linspace(0., 2.5, 51))
HISTS = {
    "mass_tautau_GeV": MASS, "mass_stable_tautau_GeV": MASS,
    "W_GeV": W, "W_from_recoil_GeV": W, "Q2_GeV2": Q2,
    "tau_stable_maxabs_GeV": RESID, "tau_direct_maxabs_GeV": RESID,
    "exclusive_maxabs_GeV": RESID, "flight_mm": FLIGHT,
    "daughter_flight_mm": FLIGHT,
    "visible_mass_GeV": VISIBLE, "invisible_mass_GeV": VISIBLE,
}
LABELS = {"ee": "ee", "emu": "eμ", "mumu": "μμ", "eh": "eh", "muh": "μh", "hh": "hh"}
NAMES = {s: f"9×{p} GeV" + (" · high acceptance" if "hiacc" in s else
                              " · high divergence" if "hidiv" in s else "")
         for s, (_, p, _) in SAMPLES.items()}
TEAL, BLUE, RED, GOLD = "#08766b", "#24559d", "#b4412c", "#ac7019"


class Hist:
    def __init__(self, edges):
        self.edges = tuple(float(x) for x in edges)
        self.bins = [0] * (len(edges) + 1)  # underflow + half-open regular bins + overflow
        self.empty_events = self.zero = 0

    def add(self, vals):
        self.empty_events += not vals
        for v in vals:
            if not math.isfinite(v):
                raise ValueError("nonfinite histogram input")
            self.bins[bisect_right(self.edges, v)] += 1
            self.zero += v == 0

    def merge(self, other):
        if self.edges != other.edges:
            raise ValueError("histogram binning mismatch")
        self.bins = [x+y for x, y in zip(self.bins, other.bins, strict=True)]
        self.empty_events += other.empty_events
        self.zero += other.zero

    def result(self):
        return dict(edges=list(self.edges), counts=self.bins[1:-1], underflow=self.bins[0],
                    overflow=self.bins[-1], empty_events=self.empty_events, exact_zero=self.zero)


class GenDistributions:
    """One event per add. Per-leg arrays may contain zero, one or two entries."""
    def __init__(self):
        self.h = {k: Hist(e) for k, e in HISTS.items()}
        self.by_channel = {c: {k: Hist(VISIBLE) for k in ("visible_mass_GeV", "invisible_mass_GeV")}
                           for c in CHANNELS}
        self.channel_n = Counter()
        self.flight_reference = np.zeros(len(FLIGHT))  # regular bins + overflow
        self.flight_n = 0

    def add(self, channel, metrics):
        for k, h in self.h.items():
            h.add(metrics.get(k, []))
        if channel in self.by_channel:
            self.channel_n[channel] += 1
            for k, h in self.by_channel[channel].items():
                h.add(metrics.get(k, []))
        for mean in metrics.get("expected_flight_mm", []):
            if not math.isfinite(mean) or mean < 0:
                raise ValueError("invalid mean decay length")
            if mean == 0:
                self.flight_reference[0] += 1
            else:
                # Proper time is exponential; scale mean leg by leg with beta*gamma.
                survival = np.exp(-np.asarray(FLIGHT)/mean)
                self.flight_reference[:-1] += -np.diff(survival)
                self.flight_reference[-1] += survival[-1]
            self.flight_n += 1

    def merge(self, other):
        for k, h in self.h.items():
            h.merge(other.h[k])
        for c in CHANNELS:
            for k, h in self.by_channel[c].items():
                h.merge(other.by_channel[c][k])
        self.channel_n.update(other.channel_n)
        self.flight_reference += other.flight_reference
        self.flight_n += other.flight_n

    def result(self):
        return {
            "histograms": {k: h.result() for k, h in self.h.items()},
            "channel_spectra": {c: {"events": self.channel_n[c], **{k: h.result() for k, h in hh.items()}}
                                for c, hh in self.by_channel.items()},
            "flight_reference_mm": dict(edges=list(FLIGHT), counts=list(self.flight_reference[:-1]),
                                        overflow=float(self.flight_reference[-1]), legs=self.flight_n),
        }


def _curve(ax, h, name, color, *, scale=1., log_x=False, linestyle="-"):
    edges = np.array(h["edges"])
    # Give exact zero and all sub-floor entries their own visible bin on log-x plots.
    if log_x and edges[0] == 0:
        edges[0] = edges[1] / 10
    ax.stairs(np.asarray(h["counts"])*scale, edges, color=color, label=name,
              linewidth=1.55, linestyle=linestyle)
    if log_x:
        ax.set_xscale("log")


def _name(sample):
    return NAMES.get(sample, sample)


def _get_stat(report, key, field):
    return report.get("metrics", {}).get(key, {}).get(field)


def _fmt(v, spec=".4g"):
    return "—" if v is None else format(v, spec)


def _sum(h):
    return sum(h["counts"])+h.get("underflow", 0)+h.get("overflow", 0)


def _flows(ax, hists):
    tails = [h.get("underflow", 0) + h.get("overflow", 0) for h in hists]
    if any(tails):
        ax.text(.98, .04, "Outside axis  " + " / ".join(map(str, tails)),
                transform=ax.transAxes, ha="right", va="bottom", fontsize=8)


def _style(ax):
    ax.spines[["right", "top"]].set_visible(False)
    ax.grid(axis="y", alpha=.16)
    ax.tick_params(labelsize=8)


def _canvas(plt, keys, cols, title):
    fig, axs = plt.subplots(len(keys), cols, figsize=(4.4*cols, 2.7*len(keys)+.6),
                            layout="constrained", squeeze=False)
    fig.suptitle(title, fontsize=15, fontweight="bold")
    for row, sample in zip(axs, keys, strict=True):
        for ax in row:
            _style(ax)
        row[0].set_ylabel(_name(sample) + "\nentries")
    return fig, axs


def _figures(samples, dest):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    keys = list(samples)
    fig, axs = _canvas(plt, keys, 3, "Generator kinematics")
    for (sample, s), row in zip(samples.items(), axs, strict=True):
        h = s["distributions"]["histograms"]
        items = [("mass_tautau_GeV", "Parent τ momenta", TEAL),
                 ("mass_stable_tautau_GeV", "Stable descendants", GOLD)]
        for k, label, col in items:
            _curve(row[0], h[k], label, col, linestyle="-" if k=="mass_tautau_GeV" else "--")
        row[0].axvline(9.46040, color="#333", ls=":", lw=1.2, label="PDG central mass")
        row[0].ticklabel_format(axis="x", style="plain", useOffset=False)
        row[0].xaxis.set_major_locator(plt.MaxNLocator(4))
        row[0].set_xlabel("Pair mass (GeV)")
        row[0].legend(frameon=False, fontsize=8)
        _flows(row[0], [h[k] for k, _, _ in items])
        for k, n, c in (("W_GeV", "From e′", TEAL), ("W_from_recoil_GeV", "From p′ + ττ", GOLD)):
            _curve(row[1], h[k], n, c, linestyle="-" if k=="W_GeV" else "--")
        row[1].legend(frameon=False, fontsize=8)
        row[1].set_xlabel("Photon–proton energy W (GeV)")
        _flows(row[1], [h["W_GeV"], h["W_from_recoil_GeV"]])
        _curve(row[2], h["Q2_GeV2"], "Generated", BLUE, log_x=True)
        row[2].set_xlabel("Photon virtuality Q² (GeV²)")
        _flows(row[2], [h["Q2_GeV2"]])
    fig.savefig(dest/"kinematics.png", dpi=150, facecolor="white")
    plt.close(fig)

    fig, axs = _canvas(plt, keys, 3, "Four-momentum closure and τ flight")
    for (sample, s), row in zip(samples.items(), axs, strict=True):
        h = s["distributions"]["histograms"]
        for k, label, color, ls in (("tau_direct_maxabs_GeV", "Direct daughters", TEAL, "-"),
                                    ("tau_stable_maxabs_GeV", "Stable descendants", RED, "--")):
            _curve(row[0], h[k], label, color, linestyle=ls, log_x=True)
        for j, label in enumerate(("τ decay", "Production vertex")):
            row[j].set_yscale("log")
            row[j].set_ylim(bottom=.75)
            row[j].set_xlabel(label + " max |Δ(E, px, py, pz)| (GeV)")
        row[0].axvline(1.e-4, color="#333", ls=":", lw=1.2, label="Flag threshold")
        row[1].axvline(1.e-3, color="#333", ls=":", lw=1.2)
        row[0].legend(frameon=False, fontsize=8)
        _flows(row[0], [h["tau_direct_maxabs_GeV"], h["tau_stable_maxabs_GeV"]])
        _curve(row[1], h["exclusive_maxabs_GeV"], "Exclusive ep", BLUE, log_x=True)
        _flows(row[1], [h["exclusive_maxabs_GeV"]])
        _curve(row[2], h["flight_mm"], "Stored endpoint", RED)
        expected = s["distributions"]["flight_reference_mm"]
        _curve(row[2], expected, "Exponential reference", TEAL)
        row[2].set_yscale("log")
        row[2].set_ylim(bottom=.75)
        row[2].set_xlabel("τ lab flight length (mm)")
        row[2].legend(frameon=False, fontsize=8)
        row[2].text(.97, .64, f'{h["flight_mm"]["exact_zero"]:,} exactly zero',
                    ha="right", transform=row[2].transAxes, fontsize=8)
    fig.savefig(dest/"closure_flight.png", dpi=150, facecolor="white")
    plt.close(fig)

    fig, axs = _canvas(plt, keys, 3, "Inclusive τ-decay channels and stable visible mass")
    for (sample, s), row in zip(samples.items(), axs, strict=True):
        d = s["decays"]["channels"]
        ix = np.arange(len(CHANNELS))
        for j, c in enumerate(CHANNELS):
            y, err, ref = (d[c].get(k) for k in ("fraction", "se", "reference"))
            if y is not None: row[0].errorbar(j-.11, y, yerr=err, fmt="o", color=TEAL,
                                               label="Generated" if j==0 else None, ms=4, capsize=2)
            if ref is not None: row[0].plot(j+.11, ref, marker="x", color=RED,
                                             label="Independent-decay reference" if j==0 else None, ms=6)
        row[0].set_xticks(ix, [LABELS[c] for c in CHANNELS])
        row[0].set_ylabel(_name(sample)+"\nchannel fraction")
        row[0].yaxis.set_major_formatter(PercentFormatter(1))
        row[0].set_ylim(bottom=0)
        row[0].legend(frameon=False, fontsize=8)
        # Separate the six curves by decay topology to retain legibility.
        for ax, chans, title in zip(row[1:], (("ee", "emu", "mumu"), ("eh", "muh", "hh")),
                                    ("Two leptonic τ decays", "At least one hadronic τ decay"), strict=True):
            for c, col in zip(chans, (TEAL, RED, BLUE), strict=True):
                h = s["distributions"]["channel_spectra"][c]["visible_mass_GeV"]
                _curve(ax, h, LABELS[c], col, scale=1/max(_sum(h),1))
            ax.set_xlabel("Visible pair mass (GeV)")
            ax.set_ylabel("Fraction per 0.25 GeV")
            ax.set_title(title, fontsize=10)
            ax.legend(frameon=False, fontsize=8, ncols=3)
    fig.savefig(dest/"decay_channels.png", dpi=150, facecolor="white")
    plt.close(fig)


def _lepton_shapes(samples, dest):
    import matplotlib.pyplot as plt
    fig, axs = _canvas(plt, list(samples), 3, "Leptonic τ decays in the parent τ rest frame")
    for (sample, s), row in zip(samples.items(), axs, strict=True):
        rest = s["decays"]["rest_frame"]
        for j, k in enumerate(("x", "costheta")):
            for flavor, color in (("e", TEAL), ("mu", BLUE)):
                h = rest[flavor][k]
                _curve(row[j], h, {"e":"e", "mu":"μ"}[flavor], color, scale=1/max(1,h["available"]))
            if k == "x" and rest["e"][k].get("reference") is not None:
                h = rest["e"][k]
                _curve(row[j], {**h, "counts": h["reference"]}, "Massless V−A guide", RED, linestyle="--")
            row[j].set_xlabel("x = 2 E*ℓ / mτ" if k=="x" else "cos θ* relative to τ helicity axis")
            row[j].set_ylabel((_name(sample)+"\n" if j==0 else "")+"Fraction per bin")
            row[j].legend(frameon=False, fontsize=8)
        pair = s["decays"]["leptonic_angle_pair"]
        mesh = row[2].pcolormesh(pair["edges"], pair["edges"], np.asarray(pair["counts"]).T,
                                 cmap="Blues", shading="flat", rasterized=True)
        row[2].set_xlabel("cos θ* of negative leg")
        row[2].set_ylabel("cos θ* of positive leg")
        row[2].set_title(f"{pair['n_events']:,} leptonic pairs, r = {_fmt(pair.get('pearson_r'),'.3f')}", fontsize=9)
        fig.colorbar(mesh, ax=row[2], label="events", shrink=.86)
    fig.savefig(dest/"leptonic.png", dpi=150, facecolor="white")
    plt.close(fig)


def _table(header, rows):
    return ["| "+" | ".join(header)+" |", "|"+"|".join(["---"]*len(header))+"|",
            *["| "+" | ".join(map(str, r))+" |" for r in rows], ""]


def _summary(samples):
    m = ["# Generator validation of exclusive Υ(1S) → τ⁺τ⁻", "",
         "All counts refer to unweighted generator entries before detector acceptance or PID. "
         "Each optics setting is evaluated separately. The two 9×275 settings share generator inputs and cannot be added as independent statistics.", "",
         "[Generator validation guide](GEN_GUIDE.md) · [Numerical audit](gen_validation/audit.json.gz) · [Input inventory](gen_validation/files.csv)", "",
         "[Archive provenance](GEN_ARCHIVE.md) · [Pre-detector source audit](GEN_SOURCE.md) · [Optics identity audit](GEN_IDENTITY.md) · [Cascade exceptions](GEN_CASCADES.md)", "",
         "## Parent and production kinematics", "",
         "The pair mass uses the generated τ four-vectors. In signal records without a 553 particle it tests the mass of the common ττ system. "
         "A compatible mass alone cannot identify the production generator, distinguish signal from continuum or establish the resonance line shape. "
         "The [PDG Υ(1S) listing](https://pdg.lbl.gov/2025/listings/rpp2025-list-upsilon-1S.pdf) gives 9.46040 GeV as the nominal mass.", ""]
    m += _table(["Optics", "Files / events", "Median ττ mass (GeV)", "5–95% mass interval (GeV)",
                 "W range (GeV)", "Q² range (GeV²)", "Events Q² ≥ 0.01 GeV²", "Median p* (GeV)"], (
        [_name(n), f"{s['n_files']:,} / {s['n_events']:,}", _fmt(_get_stat(s,"mass_tautau_GeV","median"),".6f"),
         " – ".join(_fmt(_get_stat(s,"mass_tautau_GeV",q),".6f") for q in ("q05","q95")),
         " – ".join(_fmt(_get_stat(s,"W_GeV",q),".3f") for q in ("min","max")),
         " – ".join(_fmt(_get_stat(s,"Q2_GeV2",q),".3g") for q in ("min","max")),
         f"{sum(s['distributions']['histograms']['Q2_GeV2']['counts'][Q2.index(.01):])+s['distributions']['histograms']['Q2_GeV2']['overflow']:,}",
         _fmt(_get_stat(s,"pstar_GeV","median"),".5f")] for n,s in samples.items()))
    lowest = [_get_stat(s,"W_GeV","min") for s in samples.values()]
    if all(v is not None and v > 15 for v in lowest):
        m += [f"**Near-threshold coverage.** The lowest sampled W is {min(lowest):.2f} GeV. These entries do not validate acceptance near the physical Υp threshold of about 10.40 GeV.", ""]
    m += ["![Generator pair mass, W and photon virtuality for each optics](gen_validation/kinematics.png)", "",
          "W from the scattered electron is checked against the invariant mass of the recoil proton and ττ system. "
          "The expected common τ momentum in the pair rest frame follows the two-body mass relation. "
          "Consult the numerical residuals before inferring that a production vertex conserves four-momentum. "
          "The measured Q² tail above the nominal 0.01 GeV² appearing in a source path matters for normalization. "
          "Use a generated event's measured Q² for phase-space cuts and establish the integration range independently before quoting an absolute rate.", "",
          "## Four-momentum conservation and decay vertices", "",
          "For each tested vertex the residual is the largest absolute difference among its four-vector components. "
          "A τ-decay flag corresponds to a lab residual above 0.0001 GeV, an exclusive-production flag to more than 0.001 GeV. "
          "The production vertex uses the parent τ momenta. The full-event check replaces them with the complete stable daughter system. The τ figures count legs, the table counts events with at least one failure. The first log-x interval includes zero and values below 10⁻¹⁰ GeV.", ""]
    m += _table(["Optics", "Direct τ decay flags", "Stable τ decay flags", "Production-vertex flags", "Full stable-event flags", "Max stable τ residual (GeV)", "Max exclusive ep residual (GeV)"], (
        [_name(n), *[f"{s['flag_counts'].get(k,0):,}" for k in ("tau_direct_nonclosure","tau_stable_nonclosure","exclusive_vertex_nonclosure","exclusive_stable_nonclosure")],
         _fmt(_get_stat(s,"tau_stable_maxabs_GeV","max")), _fmt(_get_stat(s,"exclusive_maxabs_GeV","max"))]
        for n,s in samples.items()))
    m += ["The table reports aggregate event counts and the largest residual per setting. "
          "The [cascade study](GEN_CASCADES.md) gives the aggregate outcome of the vertex checks. "
          "To trace a particular decay, rerun the [audit](GEN_GUIDE.md#reproduce-the-validation) on local copies of the original inputs. "
          "Check each τ, the production vertex and the complete cascade separately. Cancellation in a sum over an event can hide a failed decay vertex.", ""]
    m += _table(["Optics", "Endpoints at exactly zero / measured τ legs", "Max daughter flight (mm)",
                 "Mean expected lab flight (mm)", "Mean stored proper cτ (mm)"], (
        [_name(n), f"{s['distributions']['histograms']['flight_mm']['exact_zero']:,} / {_sum(s['distributions']['histograms']['flight_mm']):,}",
         _fmt(_get_stat(s,"daughter_flight_mm","max")), _fmt(_get_stat(s,"expected_flight_mm","mean")),
         _fmt(_get_stat(s,"proper_ctau_mm","mean"))] for n,s in samples.items()))
    legs = [s["distributions"]["histograms"]["flight_mm"] for s in samples.values()]
    if all(_sum(h)>0 and _sum(h)==h["exact_zero"] for h in legs):
        m += ["**The generator records no τ flight in these inputs.** All measured endpoints coincide with their respective production points. "
              "A displacement or secondary-vertex efficiency extracted from these events would not describe physical τ decays.", ""]
    m += ["The expected curve integrates an exponential decay-length law for *each generated τ*, with mean βγcτ from its lab momentum, stored mass and "
          "[cτ = 0.08703 mm](https://pdg.lbl.gov/2025/download/db2024.pdf#page=20). The curve is a physics reference. No vertex coordinates were smeared or replaced. "
          "Use lifetime-enabled generator inputs before testing displaced selections.", "",
          "![Decay and exclusive-production closure residuals, and measured versus expected flight](gen_validation/closure_flight.png)", "",
          "## Decay-mode composition", "",
          "Entries give **observed / expected** for each unordered pair of generator decay labels. "
          "The expectations use the [PDG 2026 inclusive τ-decay fractions](https://pdg.lbl.gov/2026/listings/rpp2026-list-tau.pdf#page=6), "
          "with B(h) = 1 − B(e) − B(μ), equal charge-conjugate rates and independent choices of decay flavour. Radiative leptonic decays belong to e or μ.", ""]
    m += _table(["Optics", *[LABELS[c] for c in CHANNELS], "Six-channel χ² p"], (
        [_name(n), *[f"{s['decays']['channels'][c]['n']:,} / {s['decays']['channels'][c]['expected']:,.1f}" for c in CHANNELS],
         _fmt(s['decays']['tests']['pdg_six_channels']['p_value'])] for n,s in samples.items()))
    m += ["These comparisons use the sampled detector files and fixed reference central values. The [generator validation guide](GEN_GUIDE.md) compares the full generator population and independent control samples. An observed pair fraction counts each classified event once. "
          "The numerical output also tests charge exchange and dependence of the two flavour choices. "
          "Flavour agreement by itself leaves τ spin correlations unconstrained.", "",
          "![Observed vs reference τ channels, and visible mass for each channel](gen_validation/decay_channels.png)", "",
          "![Lepton energies and angles in the tau rest frame](gen_validation/leptonic.png)", "",
          "The rest-frame energy variable is x = 2E*ℓ/mτ. The [tree-level, massless, angle-integrated V−A guide](https://pdg.lbl.gov/1998/taudec_s035225.pdf) has density 2x²(3−2x). "
          "A massive muon, photon radiation, the event-record treatment of decay copies and finite binning can change the observed shape. "
          "The two-dimensional plot uses events with two leptonic decays and reports the Pearson correlation of the two helicity angles’ cosines. The [pion polarimeter check](GEN_SPIN.md) tests a longitudinal spin correlation against unrelated pairs in the source events. A precision spin-model comparison also requires a documented generator polarization and decay model.", ""]
    m += ["## Event record and scope", ""]
    m += _table(["Optics", "Classified / processed", "Explicit Υ records", "Implicit γ*p vertex", "Independent label mismatches", "Lab / head-on particle-content mismatches"], (
        [_name(n), f"{s['decays'].get('classified',0):,} / {s['n_events']:,}",
         s.get('classification_counts',{}).get("source/explicit_553",0),
         s.get('classification_counts',{}).get("source/slight_gamma_p_vertex",0),
         sum(s.get("classification_disagreement",{}).values()),
         s.get("frame",{}).get("counts",{}).get("content_mismatches","—")]
        for n,s in samples.items()))
    m += _table(["Optics", "Wrong primary ν content (events)", "Additional or different stable ν content (events)", "Zero scalar / empty vector weights"], (
        [_name(n), s["flag_counts"].get("unexpected_primary_neutrinos",0),
         s["flag_counts"].get("stable_neutrinos_differ_from_primary",0),
         f"{s.get('header_counts',{}).get('zero_scalar',0):,} / {s.get('header_counts',{}).get('empty_vector',0):,}"] for n,s in samples.items()))
    m += ["In a leptonic decay the primary vertex contains two neutrinos, and in a hadronic decay it contains one. Secondary generator decays can add neutrinos to the stable final state. Keep all descendants when calculating missing four-momentum. The audit tabulates the distribution of signed neutrino species and multiplicities for each τ charge. Zero or absent event weights supply no absolute rate.", ""]
    m += ["The [source audit](GEN_SOURCE.md) checks the records before detector simulation. The checks on this page inspect the generator particles embedded in the detector files. "
          "The inventory records the selected files and hashes. Neither the optical configurations nor repeated stored copies of the truth record provide independent physics replicas. "
          "The decay fractions, rest-frame shapes and conservation checks can test specific generator properties. They do not establish a production cross section or a validated τ spin model.", ""]
    return m


def render(samples, output_dir):
    """Write an audit note to output_dir and figures to its gen_validation subfolder."""
    if not samples:
        raise ValueError("no sample summaries to render")
    out = Path(output_dir)
    dest = out/"gen_validation"
    dest.mkdir(exist_ok=True, parents=True)
    _figures(samples, dest)
    _lepton_shapes(samples, dest)
    (out/"GEN_VALIDATION.md").write_text("\n".join(_summary(samples)), encoding="utf-8")
