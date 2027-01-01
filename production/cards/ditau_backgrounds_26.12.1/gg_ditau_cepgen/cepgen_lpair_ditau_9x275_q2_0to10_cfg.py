import Config.Core as cepgen
from Config.PDG_cfi import PDG
from Config.generator_cfi import generator as _gen
from FormFactors.standardDipole_cfi import standardDipole
from FormFactors.pointLikeFermion_cfi import pointLikeFermion
from Config.Hadronisation.pythia8_cfi import pythia8 as _pythia8

# Exact 4-body Vermaseren QED two-photon process: e- p -> e-' p' (gamma* gamma* -> tau+ tau-)
# Beam 1 (+z): proton; Beam 2 (-z): electron (matches ePIC head-on convention before abconv).
process = cepgen.Module('lpair',
    processParameters = cepgen.Parameters(
        mode = cepgen.ProcessMode.ElasticElastic,
        pair = PDG.tau,
    ),
    inKinematics = cepgen.Parameters(
        pdgIds = (2212, 11),
        formFactors = [standardDipole, pointLikeFermion],
        pz = (275.0, 9.0),
    ),
    outKinematics = cepgen.Parameters(
        q2 = [(0.0, 10.0), (0.0, 10.0)],
        pt = (0.0,),
        invmass = (3.55372,),
    ),
)

# Note: on-shell tau+ tau- decays are performed post-unweighting by Pythia 8.316
# (normalize_hepmc3 --pythia8-decay-taus, c*tau < 10 mm) so Vegas integrates the
# pure 4-body QED amplitude without invoking Pythia8 on every integrand evaluation.
integrator = cepgen.Module('Vegas',
    numFunctionCalls = 25000,
    iterations = 6,
)

generator = _gen.clone(
    numEvents = 100000,
    printEvery = 250,
    numThreads = 1,
    numPoints = 40,
    worker = cepgen.Module('grid_optimised', binSize = 2),
)

hepmc = cepgen.Module('hepmc', filename='cepgen_lpair_ditau_9x275_q2_0to10.hepmc')
output = cepgen.Sequence(hepmc)
