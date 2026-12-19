"""
Data/MC scale factors for the bbDM exercise, read with correctionlib from the official
CMS POG files (jsonpog-integration on CVMFS).

Each function returns a **per-event** weight for MC. The full event weight is the product
of the components that apply to the selected objects:

- pileup:   reweights the MC pileup profile to the one measured in data
- b-tag:    DeepJet medium WP, fixed-WP "method 1a" (uses MC tagging efficiencies)
- electron: ID SF for the selected (cut-based) electrons
- muon:     tight ID x tight relative isolation SF for the selected muons

Note: the exercise samples are 2017 (94X, pre-UL) NanoAOD, while the POG files provide
2017 **UL** corrections. Using them here is an approximation that is fine for teaching.
Trigger SFs for the MET triggers are analysis-specific and not part of the POG files.
"""

import os
from functools import lru_cache

import awkward as ak
import correctionlib
import numpy as np

POG_DIR = os.environ.get("BBDM_POG_DIR", "/cvmfs/cms.cern.ch/rsync/cms-nanoAOD/jsonpog-integration/POG")
ERA = "2017_UL"

# cutBased values in NanoAOD: 1 = veto, 2 = loose, 3 = medium, 4 = tight
ELECTRON_WP_NAMES = {1: "Veto", 2: "Loose", 3: "Medium", 4: "Tight"}

# pT bins (GeV) for the MC b-tagging efficiency
BTAG_EFF_PT_EDGES = np.array([20, 30, 50, 70, 100, 140, 200, 300, 600, 1e5])


@lru_cache(maxsize=None)
def _correction_set(pog, filename):
    return correctionlib.CorrectionSet.from_file(os.path.join(POG_DIR, pog, ERA, filename))


def _flat(x):
    """Jagged awkward array -> flat NumPy array (one entry per object)."""
    return np.asarray(ak.to_numpy(ak.flatten(x)))


def _product_per_event(per_object, objects):
    """Multiply per-object values within each event (1 for events without objects)."""
    return ak.prod(ak.unflatten(per_object, ak.num(objects)), axis=1)


def pileup_weight(events, variation="nominal"):
    """Pileup weight from the true number of interactions; variation: nominal / up / down."""
    corr = _correction_set("LUM", "puWeights.json.gz")["Collisions17_UltraLegacy_goldenJSON"]
    n_true = np.clip(ak.to_numpy(events.Pileup.nTrueInt), 0, 99)
    return ak.Array(corr.evaluate(n_true, variation))


def electron_sf(electrons, cut_based_min=2, variation="sf"):
    """Product of electron ID SFs per event; variation: sf / sfup / sfdown."""
    corr = _correction_set("EGM", "electron.json.gz")["UL-Electron-ID-SF"]
    eta_sc = np.clip(_flat(electrons.eta + electrons.deltaEtaSC), -2.499, 2.499)  # SFs use supercluster eta
    pt = np.clip(_flat(electrons.pt), 10.0, 499.9)
    sf = corr.evaluate("2017", variation, ELECTRON_WP_NAMES[cut_based_min], eta_sc, pt)
    return _product_per_event(sf, electrons)


def muon_sf(muons, variation="nominal"):
    """Product of muon tight-ID x tight-isolation SFs per event; variation: nominal / systup / systdown."""
    cset = _correction_set("MUO", "muon_Z.json.gz")
    abs_eta = np.clip(np.abs(_flat(muons.eta)), 0.0, 2.399)
    pt = np.clip(_flat(muons.pt), 15.0, 199.9)
    sf_id = cset["NUM_TightID_DEN_TrackerMuons"].evaluate(abs_eta, pt, variation)
    sf_iso = cset["NUM_TightRelIso_DEN_TightIDandIPCut"].evaluate(abs_eta, pt, variation)
    return _product_per_event(sf_id * sf_iso, muons)


def btag_efficiencies(jets, wp_value):
    """
    MC b-tagging efficiency per hadron flavour (5 = b, 4 = c, 0 = light) in pT bins,
    measured on the given (MC) jets: {flavour: array of efficiencies}.
    """
    pt = _flat(jets.pt)
    flavour = _flat(jets.hadronFlavour)
    tagged = _flat(ak.fill_none(jets.btagDeepFlavB > wp_value, False))
    eff = {}
    for flav in (5, 4, 0):
        sel = flavour == flav
        n_all, _ = np.histogram(pt[sel], bins=BTAG_EFF_PT_EDGES)
        n_tag, _ = np.histogram(pt[sel & tagged], bins=BTAG_EFF_PT_EDGES)
        eff[flav] = np.clip(np.divide(n_tag, n_all, out=np.full(len(n_all), 0.5), where=n_all > 0), 1e-3, 0.999)
    return eff


def btag_weight(jets, wp_value, efficiencies=None, variation="central"):
    """
    Fixed-WP b-tagging event weight ("method 1a"):

        w = prod_{tagged} SF_i * prod_{not tagged} (1 - SF_i * eff_i) / (1 - eff_i)

    SFs: deepJet_comb for b and c jets, deepJet_incl for light jets (medium WP).
    variation: central / up / down. Efficiencies default to the ones measured on `jets`.
    """
    if efficiencies is None:
        efficiencies = btag_efficiencies(jets, wp_value)
    cset = _correction_set("BTV", "btagging.json.gz")
    pt = np.clip(_flat(jets.pt), 20.0, 999.0)
    abs_eta = np.clip(np.abs(_flat(jets.eta)), 0.0, 2.499)
    flavour = _flat(jets.hadronFlavour)
    tagged = _flat(ak.fill_none(jets.btagDeepFlavB > wp_value, False))

    heavy = flavour > 0
    sf = np.ones(len(pt))
    sf[heavy] = cset["deepJet_comb"].evaluate(variation, "M", flavour[heavy], abs_eta[heavy], pt[heavy])
    sf[~heavy] = cset["deepJet_incl"].evaluate(variation, "M", 0, abs_eta[~heavy], pt[~heavy])

    pt_bin = np.clip(np.digitize(pt, BTAG_EFF_PT_EDGES) - 1, 0, len(BTAG_EFF_PT_EDGES) - 2)
    eff = np.select([flavour == 5, flavour == 4], [efficiencies[5][pt_bin], efficiencies[4][pt_bin]],
                    default=efficiencies[0][pt_bin])
    per_jet = np.where(tagged, sf, (1.0 - sf * eff) / (1.0 - eff))
    return _product_per_event(per_jet, jets)
