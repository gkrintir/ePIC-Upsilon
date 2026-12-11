// Batch C++17 Yee dielectron + full-kinematics reconstruction for RNTuple arrays.
// Shares UpsilonEleID::BuildRecoEnergyMap from macros/ElectronFinder.C and
// reproduces production/bh_reconstruction.hxx and macros/DVMP_Upsilon_Analysis.C.

#define UPSILON_ELEID_CORE_ONLY
#include "macros/ElectronFinder.C"
#undef UPSILON_ELEID_CORE_ONLY

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kEMass = 0.000511;
constexpr double kPMass = 0.938272;
constexpr double kUps1S = 9.46030;
constexpr double kUps2S = 10.02326;
constexpr double kUps3S = 10.35520;
constexpr double kEeBeam = 9.0;

struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;
    double Mag2() const { return x * x + y * y + z * z; }
    double Mag() const { return std::sqrt(Mag2()); }
    double Perp() const { return std::sqrt(x * x + y * y); }
    double Dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
    Vec3 Cross(const Vec3& o) const {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    Vec3 Unit() const {
        const double m = Mag();
        return m == 0.0 ? Vec3{0.0, 0.0, 0.0} : Vec3{x / m, y / m, z / m};
    }
};

struct Vec4 {
    double px = 0.0, py = 0.0, pz = 0.0, e = 0.0;

    Vec4() = default;
    Vec4(double x, double y, double z, double t) : px(x), py(y), pz(z), e(t) {}

    void SetXYZM(double x, double y, double z, double m) {
        px = x;
        py = y;
        pz = z;
        e = m >= 0.0 ? std::sqrt(x * x + y * y + z * z + m * m)
                     : std::sqrt(std::max(x * x + y * y + z * z - m * m, 0.0));
    }

    Vec3 Vect() const { return {px, py, pz}; }
    double P() const { return std::sqrt(px * px + py * py + pz * pz); }
    double Pt() const { return std::sqrt(px * px + py * py); }
    double Pz() const { return pz; }
    double E() const { return e; }
    double M2() const { return e * e - (px * px + py * py + pz * pz); }
    double M() const {
        const double mm = M2();
        return mm < 0.0 ? -std::sqrt(-mm) : std::sqrt(mm);
    }
    double CosTheta() const {
        const double ptot = P();
        return ptot == 0.0 ? 1.0 : pz / ptot;
    }
    double Theta() const {
        return (px == 0.0 && py == 0.0 && pz == 0.0) ? 0.0 : std::atan2(Pt(), pz);
    }
    double Phi() const {
        return (px == 0.0 && py == 0.0) ? 0.0 : std::atan2(py, px);
    }
    double Eta() const {
        const double ct = CosTheta();
        if (ct * ct < 1.0) return -0.5 * std::log((1.0 - ct) / (1.0 + ct));
        if (pz == 0.0) return 0.0;
        return pz > 0.0 ? 10e10 : -10e10;
    }
    double Rapidity() const {
        return 0.5 * std::log((e + pz) / (e - pz));
    }
    double DeltaR(const Vec4& o) const {
        const double deta = Eta() - o.Eta();
        double dphi = Phi() - o.Phi();
        while (dphi >= kPi) dphi -= 2.0 * kPi;
        while (dphi < -kPi) dphi += 2.0 * kPi;
        return std::sqrt(deta * deta + dphi * dphi);
    }
    double Dot(const Vec4& o) const {
        return e * o.e - (px * o.px + py * o.py + pz * o.pz);
    }
    Vec4 operator+(const Vec4& o) const { return {px + o.px, py + o.py, pz + o.pz, e + o.e}; }
    Vec4 operator-(const Vec4& o) const { return {px - o.px, py - o.py, pz - o.pz, e - o.e}; }
};

inline double MinUpsilonDiff(double m) {
    return std::min({std::abs(m - kUps1S), std::abs(m - kUps2S), std::abs(m - kUps3S)});
}

}  // namespace

extern "C" {

struct YeeBHEventOut {
    int32_t valid;
    int32_t tagged;
    int32_t topology;
    int32_t ntracks_central;
    int32_t ntracks_tagger;
    double mass;
    double pt;
    double y;
    double w;
    double q2;
    double epz;
    double proton_p;
    double eplus_pt;
    double eplus_eta;
    double eminus_pt;
    double eminus_eta;
    double scat_pt;
    double scat_eta;
    double scat_e;
    double t_ex;
    double t_babe;
    double t_exbabe;
    double t_proj;
    double proj_scale;
};

int yee_bh_reconstruct_chunk(
    int64_t n_events,
    double proton_beam,
    uint32_t central_track_id,
    uint32_t b0_track_id,
    uint32_t barrel_id,
    uint32_t backward_id,
    uint32_t forward_id,
    const int64_t* central_counts,
    const int64_t* b0_counts,
    // ReconstructedChargedParticles CSR
    const int64_t* rcp_off,
    const float* rcp_px,
    const float* rcp_py,
    const float* rcp_pz,
    const float* rcp_charge,
    const uint32_t* rcp_tbegin,
    const uint32_t* rcp_tend,
    // _ReconstructedChargedParticles_tracks CSR
    const int64_t* rcptr_off,
    const uint32_t* rcptr_cid,
    const int32_t* rcptr_idx,
    // Barrel clusters & matches CSR
    const int64_t* bar_cl_off, const float* bar_cl_e,
    const int64_t* bar_m_off, const uint32_t* bar_tr_cid, const int32_t* bar_tr_idx,
    const uint32_t* bar_cl_cid, const int32_t* bar_cl_idx,
    // Backward (EndcapN) clusters & matches CSR
    const int64_t* endn_cl_off, const float* endn_cl_e,
    const int64_t* endn_m_off, const uint32_t* endn_tr_cid, const int32_t* endn_tr_idx,
    const uint32_t* endn_cl_cid, const int32_t* endn_cl_idx,
    // Forward (EndcapP) clusters & matches CSR
    const int64_t* endp_cl_off, const float* endp_cl_e,
    const int64_t* endp_m_off, const uint32_t* endp_tr_cid, const int32_t* endp_tr_idx,
    const uint32_t* endp_cl_cid, const int32_t* endp_cl_idx,
    // TaggerTrackerReconstructedParticles CSR
    const int64_t* tag_off, const float* tag_px, const float* tag_py, const float* tag_pz,
    // ForwardRomanPotRecParticles CSR
    const int64_t* rp_off, const float* rp_px, const float* rp_py, const float* rp_pz, const float* rp_e,
    // ForwardOffMRecParticles CSR
    const int64_t* om_off, const float* om_px, const float* om_py, const float* om_pz, const float* om_e,
    YeeBHEventOut* out,
    char* err_buf,
    size_t err_cap)
{
    try {
        using UpsilonEleID::ObjectKey;
        const Vec4 k_beam(0.0, 0.0, -kEeBeam, kEeBeam);
        const Vec4 p_beam(0.0, 0.0, proton_beam, std::hypot(proton_beam, kPMass));

        for (int64_t ev = 0; ev < n_events; ++ev) {
            YeeBHEventOut row{};
            row.valid = 0;
            row.tagged = 0;
            row.topology = 0;
            const int64_t p0 = rcp_off[ev], p1 = rcp_off[ev + 1];
            const size_t n_part = static_cast<size_t>(p1 - p0);
            const int64_t t0 = tag_off[ev], t1 = tag_off[ev + 1];
            const size_t n_tag = static_cast<size_t>(t1 - t0);
            row.ntracks_central = static_cast<int32_t>(n_part);
            row.ntracks_tagger = static_cast<int32_t>(n_tag);
            row.mass = row.pt = row.y = row.w = row.q2 = row.epz = row.proton_p = -999.0;
            row.eplus_pt = row.eplus_eta = row.eminus_pt = row.eminus_eta = -999.0;
            row.scat_pt = row.scat_eta = row.scat_e = -999.0;
            row.t_ex = row.t_babe = row.t_exbabe = row.t_proj = -999.0;
            row.proj_scale = 0.0;

            // 1. Track-cluster energy map via UpsilonEleID::BuildRecoEnergyMap
            std::set<ObjectKey> available;
            const size_t n_central = static_cast<size_t>(central_counts[ev]);
            const size_t n_b0 = static_cast<size_t>(b0_counts[ev]);
            for (size_t i = 0; i < n_central; ++i) available.insert({central_track_id, static_cast<int>(i)});
            for (size_t i = 0; i < n_b0; ++i) available.insert({b0_track_id, static_cast<int>(i)});

            const int64_t r0 = rcptr_off[ev], r1 = rcptr_off[ev + 1];
            const size_t n_refs = static_cast<size_t>(r1 - r0);
            std::vector<std::vector<ObjectKey>> refs(n_part);
            for (size_t i = 0; i < n_part; ++i) {
                const uint32_t b = rcp_tbegin[p0 + i], e = rcp_tend[p0 + i];
                if (b > e || e > n_refs) throw std::runtime_error("Invalid particle track range");
                for (uint32_t j = b; j < e; ++j) {
                    refs[i].push_back({rcptr_cid[r0 + j], rcptr_idx[r0 + j]});
                }
            }

            std::vector<UpsilonEleID::RecoCluster> clusters;
            std::vector<UpsilonEleID::RecoLink> links;
            auto add_calo = [&](uint32_t cid, const int64_t* cl_off, const float* cl_e,
                                const int64_t* m_off, const uint32_t* tr_cid, const int32_t* tr_idx,
                                const uint32_t* c_cid, const int32_t* c_idx) {
                const int64_t c0 = cl_off[ev], c1 = cl_off[ev + 1];
                for (int64_t i = c0; i < c1; ++i) {
                    clusters.push_back({{cid, static_cast<int>(i - c0)}, cl_e[i], true});
                }
                const int64_t m0 = m_off[ev], m1 = m_off[ev + 1];
                for (int64_t i = m0; i < m1; ++i) {
                    if (tr_cid[i] != central_track_id || c_cid[i] != cid)
                        throw std::runtime_error("ECAL relation targets a different collection");
                    links.push_back({{tr_cid[i], tr_idx[i]}, {c_cid[i], c_idx[i]}});
                }
            };
            add_calo(barrel_id, bar_cl_off, bar_cl_e, bar_m_off, bar_tr_cid, bar_tr_idx, bar_cl_cid, bar_cl_idx);
            add_calo(backward_id, endn_cl_off, endn_cl_e, endn_m_off, endn_tr_cid, endn_tr_idx, endn_cl_cid, endn_cl_idx);
            add_calo(forward_id, endp_cl_off, endp_cl_e, endp_m_off, endp_tr_cid, endp_tr_idx, endp_cl_cid, endp_cl_idx);

            const std::vector<double> energy = UpsilonEleID::BuildRecoEnergyMap(refs, available, clusters, links).energy;

            // 2. Forward proton tagging (RomanPot first, then OffM)
            bool found_proton = false;
            Vec4 v_scat_p;
            auto check_proton = [&](const int64_t* off, const float* px, const float* py,
                                    const float* pz, const float* eng) {
                if (found_proton) return;
                for (int64_t i = off[ev]; i < off[ev + 1]; ++i) {
                    if (eng[i] > 0.5 * proton_beam) {
                        const double z_pos = pz[i] < 0.0f ? -double(pz[i]) : double(pz[i]);
                        v_scat_p.SetXYZM(px[i], py[i], z_pos, kPMass);
                        row.proton_p = std::hypot(double(px[i]), double(py[i]), double(pz[i]));
                        found_proton = true;
                        break;
                    }
                }
            };
            check_proton(rp_off, rp_px, rp_py, rp_pz, rp_e);
            check_proton(om_off, om_px, om_py, om_pz, om_e);
            row.tagged = static_cast<int32_t>(found_proton && std::isfinite(row.proton_p) && row.proton_p > 0.0);

            // 3. Electron ID and tagger candidates
            std::vector<Vec4> particles(n_part);
            for (size_t i = 0; i < n_part; ++i) {
                particles[i].SetXYZM(rcp_px[p0 + i], rcp_py[p0 + i], rcp_pz[p0 + i], kEMass);
            }
            std::vector<Vec4> plus, minus, far;
            for (size_t i = 0; i < n_part; ++i) {
                const auto& p = particles[i];
                if (!(p.P() > 0.0 && energy[i] / p.P() >= 0.8 && energy[i] / p.P() <= 1.2)) continue;
                double cone = energy[i];
                for (size_t j = 0; j < n_part; ++j) {
                    if (i != j && p.DeltaR(particles[j]) < 0.4) cone += energy[j];
                }
                if (energy[i] / cone < 0.9) continue;
                const float q = rcp_charge[p0 + i];
                if (q > 0.5f) plus.push_back(p);
                if (q < -0.5f) minus.push_back(p);
            }
            for (int64_t i = t0; i < t1; ++i) {
                Vec4 tp;
                tp.SetXYZM(tag_px[i], tag_py[i], tag_pz[i], kEMass);
                if (tp.Pz() < 0.0 && tp.Eta() < -4.0) far.push_back(tp);
            }

            // 4. Combinatorics (Scenario 1 central + Scenario 2 tagger)
            double best = 999.0;
            int scenario = 0;
            Vec4 pair, v_eplus, v_eminus, scattered;
            for (const auto& pos : plus) {
                for (const auto& decay : minus) {
                    for (const auto& scat : minus) {
                        if (&decay == &scat || scat.Pz() >= 0.0) continue;
                        const Vec4 ee = pos + decay;
                        const double diff = MinUpsilonDiff(ee.M());
                        if (diff < best) {
                            best = diff;
                            pair = ee;
                            v_eplus = pos;
                            v_eminus = decay;
                            scattered = scat;
                            scenario = 1;
                        }
                    }
                }
            }
            if (!far.empty()) {
                for (const auto& pos : plus) {
                    for (const auto& decay : minus) {
                        const Vec4 ee = pos + decay;
                        const double diff = MinUpsilonDiff(ee.M());
                        if (diff >= best) continue;
                        const double expected = kEeBeam - 0.5 * (ee.E() - ee.Pz());
                        double best_p = 9999.0;
                        for (const auto& scat : far) {
                            const double d = std::abs(scat.P() - expected);
                            if (d < best_p) {
                                best_p = d;
                                best = diff;
                                pair = ee;
                                v_eplus = pos;
                                v_eminus = decay;
                                scattered = scat;
                                scenario = 2;
                            }
                        }
                    }
                }
            }

            if (best == 999.0) {
                out[ev] = row;
                continue;
            }

            // 5. Kinematics & t estimators matching DVMP_Upsilon_Analysis.C
            row.valid = 1;
            row.topology = (scenario == 1) ? (found_proton ? 1 : 3) : (found_proton ? 2 : 4);
            const Vec4 photon = k_beam - scattered;
            const double y_e = p_beam.Dot(photon) / p_beam.Dot(k_beam);
            double w = (p_beam + photon).M();
            double q2 = -photon.M2();
            if (!(y_e > 0.045)) {
                const double ae = std::tan(0.5 * scattered.Theta());
                const double ah = (pair.E() - pair.Pz()) / pair.Pt();
                const double yda = ah / (ae + ah);
                q2 = 4.0 * kEeBeam * kEeBeam / (ae * (ae + ah));
                const double xda = q2 / (4.0 * kEeBeam * proton_beam * yda);
                w = std::sqrt(kPMass * kPMass + q2 * (1.0 / xda - 1.0));
            }
            row.mass = pair.M();
            row.pt = pair.Pt();
            row.y = pair.Rapidity();
            row.w = w;
            row.q2 = q2;
            row.epz = (scattered.E() - scattered.Pz()) + (pair.E() - pair.Pz());
            row.eplus_pt = v_eplus.Pt();
            row.eplus_eta = v_eplus.Eta();
            row.eminus_pt = v_eminus.Pt();
            row.eminus_eta = v_eminus.Eta();
            row.scat_pt = scattered.Pt();
            row.scat_eta = scattered.Eta();
            row.scat_e = scattered.E();
            row.t_ex = std::abs((photon - pair).M2());

            if (found_proton) {
                row.t_babe = std::abs(-(p_beam - v_scat_p).M2());
                const Vec4 p_miss = k_beam + p_beam - scattered - pair;
                const double p_mag = p_miss.P();
                const double th = v_scat_p.Theta();
                const double ph = v_scat_p.Phi();
                Vec4 v_corr;
                v_corr.SetXYZM(p_mag * std::sin(th) * std::cos(ph),
                               p_mag * std::sin(th) * std::sin(ph),
                               p_mag * std::cos(th), kPMass);
                row.t_exbabe = std::abs(-(p_beam - v_corr).M2());
            }

            const Vec3 n_hat = k_beam.Vect().Cross(scattered.Vect()).Unit();
            const double dot_n = pair.Vect().Dot(n_hat);
            const double t_n = dot_n * dot_n;
            const double abs_t = found_proton ? row.t_exbabe : row.t_ex;
            const double t_x = (abs_t > t_n) ? (abs_t - t_n) : 0.0;
            const double omega = std::atan2(std::sqrt(t_x), std::sqrt(t_n));
            const double omega_max = kPi / 12.0;
            if (omega < omega_max) {
                row.t_proj = abs_t;
                row.proj_scale = (0.5 * kPi) / omega_max;  // 6.0
            }

            out[ev] = row;
        }
        return 0;
    } catch (const std::exception& exc) {
        if (err_buf && err_cap > 0) {
            std::strncpy(err_buf, exc.what(), err_cap - 1);
            err_buf[err_cap - 1] = '\0';
        }
        return 1;
    }
}

}  // extern "C"
