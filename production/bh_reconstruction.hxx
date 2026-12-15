#ifndef EPIC_UPSILON_BH_RECONSTRUCTION_HXX
#define EPIC_UPSILON_BH_RECONSTRUCTION_HXX

// RNTuple adapter for the full-calorimeter, stored-match Yee electron ID.
// The December files already contain reconstructed track–cluster relations.
#define UPSILON_ELEID_CORE_ONLY
#include "macros/ElectronFinder.C"
#undef UPSILON_ELEID_CORE_ONLY
#include <ROOT/RVec.hxx>
#include <TLorentzVector.h>

namespace YeeBH {
template <class T> using Row = ROOT::VecOps::RVec<T>;
using UInt = std::uint32_t;
using UpsilonEleID::ObjectKey;

struct Calo {
    UInt id;
    const Row<float>& energy;
    const Row<UInt>& trackIDs;
    const Row<int>& tracks;
    const Row<UInt>& clusterIDs;
    const Row<int>& clusters;
};

inline std::vector<double> Energies(UInt trackID, size_t trackCount, UInt b0ID, size_t b0Count,
                                    const Row<UInt>& begin, const Row<UInt>& end,
                                    const Row<UInt>& ids, const Row<int>& indices,
                                    const Calo& barrel, const Calo& backward, const Calo& forward) {
    std::set<ObjectKey> available;
    for (size_t i = 0; i < trackCount; ++i) available.insert({trackID, int(i)});
    // December RECO also links charged B0 particles. Validate those identities;
    // only a track linked to a central ECAL cluster can pass the Yee electron ID.
    for (size_t i = 0; i < b0Count; ++i) available.insert({b0ID, int(i)});
    if (begin.size() != end.size() || ids.size() != indices.size())
        throw std::runtime_error("Inconsistent particle-to-track relation lengths");
    std::vector<std::vector<ObjectKey>> refs(begin.size());
    for (size_t i = 0; i < begin.size(); ++i) {
        if (begin[i] > end[i] || end[i] > ids.size()) throw std::runtime_error("Invalid particle track range");
        for (size_t j = begin[i]; j < end[i]; ++j) refs[i].push_back({ids[j], indices[j]});
    }
    std::vector<UpsilonEleID::RecoCluster> clusters;
    std::vector<UpsilonEleID::RecoLink> links;
    for (const Calo& c : {barrel, backward, forward}) {
        for (size_t i = 0; i < c.energy.size(); ++i) clusters.push_back({{c.id, int(i)}, c.energy[i], true});
        if (c.tracks.size() != c.trackIDs.size() || c.tracks.size() != c.clusterIDs.size() ||
            c.tracks.size() != c.clusters.size()) throw std::runtime_error("Invalid ECAL link lengths");
        for (size_t i = 0; i < c.tracks.size(); ++i) {
            if (c.trackIDs[i] != trackID || c.clusterIDs[i] != c.id) throw std::runtime_error("ECAL relation targets a different collection");
            links.push_back({{c.trackIDs[i], c.tracks[i]}, {c.clusterIDs[i], c.clusters[i]}});
        }
    }
    return UpsilonEleID::BuildRecoEnergyMap(refs, available, clusters, links).energy;
}

struct Momenta {
    const Row<float>& x;
    const Row<float>& y;
    const Row<float>& z;
    size_t size() const {
        if (x.size() != y.size() || x.size() != z.size()) throw std::runtime_error("Inconsistent momentum lengths");
        return x.size();
    }
    TLorentzVector electron(size_t i) const {
        TLorentzVector p;
        p.SetXYZM(x[i], y[i], z[i], 0.000511);
        return p;
    }
};

inline std::vector<TLorentzVector> leptons(const Momenta& p) {
    std::vector<TLorentzVector> result;
    for (size_t i = 0, n = p.size(); i < n; ++i) result.push_back(p.electron(i));
    return result;
}

inline double protonMomentum(double beam, const Momenta& p, const Row<float>& energy) {
    if (p.size() != energy.size()) throw std::runtime_error("Inconsistent forward proton lengths");
    for (size_t i = 0; i < energy.size(); ++i)
        if (energy[i] > 0.5 * beam) return std::hypot(double(p.x[i]), double(p.y[i]), double(p.z[i]));
    return -999.;
}

struct Candidate {
    bool valid = false;
    double mass = -999., w = -999., epz = -999.;
};

// Follow the two reconstruction scenarios in DVMP_Upsilon_Analysis.C. Even a
// continuum pair is ranked by distance to the nearest of the three signal masses.
inline Candidate Reconstruct(double beam, const Momenta& tracks, const Row<float>& charge,
                             const std::vector<double>& energy, const Momenta& tagger) {
    const auto particles = leptons(tracks);
    if (charge.size() != particles.size() || energy.size() != particles.size())
        throw std::runtime_error("Inconsistent charged-particle lengths");
    std::vector<TLorentzVector> plus, minus, far;
    for (size_t i = 0; i < particles.size(); ++i) {
        const auto& p = particles[i];
        if (!(p.P() > 0 && energy[i] / p.P() >= 0.8 && energy[i] / p.P() <= 1.2)) continue;
        double cone = energy[i];
        for (size_t j = 0; j < particles.size(); ++j)
            if (i != j && p.DeltaR(particles[j]) < 0.4) cone += energy[j];
        if (energy[i] / cone < 0.9) continue;
        if (charge[i] > 0.5) plus.push_back(p);
        if (charge[i] < -0.5) minus.push_back(p);
    }
    for (const auto& p : leptons(tagger)) if (p.Pz() < 0 && p.Eta() < -4.) far.push_back(p);

    double best = 999.;
    TLorentzVector pair, scattered;
    const auto difference = [](const TLorentzVector& ee) {
        const double m = ee.M();
        return std::min({std::abs(m - 9.46030), std::abs(m - 10.02326), std::abs(m - 10.35520)});
    };
    for (const auto& pos : plus) for (const auto& decay : minus) for (const auto& scat : minus) {
        if (&decay == &scat || scat.Pz() >= 0.) continue;
        const auto ee = pos + decay;
        const double diff = difference(ee);
        if (diff < best) { best = diff; pair = ee; scattered = scat; }
    }
    if (!far.empty()) for (const auto& pos : plus) for (const auto& decay : minus) {
        const auto ee = pos + decay;
        const double diff = difference(ee);
        if (diff >= best) continue;
        const double expected = 9. - 0.5 * (ee.E() - ee.Pz());
        double bestP = 9999.;
        for (const auto& scat : far) {
            const double d = std::abs(scat.P() - expected);
            if (d < bestP) { bestP = d; best = diff; pair = ee; scattered = scat; }
        }
    }
    if (best == 999.) return {};
    const TLorentzVector k(0, 0, -9., 9.), proton(0, 0, beam, std::hypot(beam, 0.938272));
    const auto photon = k - scattered;
    const double y = proton.Dot(photon) / proton.Dot(k);
    double w = (proton + photon).M();
    if (!(y > 0.045)) {
        const double ae = std::tan(0.5 * scattered.Theta()), ah = (pair.E() - pair.Pz()) / pair.Pt();
        const double yda = ah / (ae + ah), q2 = 4. * 9. * 9. / (ae * (ae + ah));
        const double xda = q2 / (4. * 9. * beam * yda);
        w = std::sqrt(0.938272 * 0.938272 + q2 * (1. / xda - 1.));
    }
    return {true, pair.M(), w, scattered.E() - scattered.Pz() + pair.E() - pair.Pz()};
}
} // namespace YeeBH
#endif
