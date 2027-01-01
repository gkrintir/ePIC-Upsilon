// Normalize HepMC3 events from CepGen or eSTARlight into the ePIC 26.12.1
// orderA convention (beam status=4, final-state status=1, decayed mothers
// status=2, internal virtual photons status=13), attach GenCrossSection in pb,
// and optionally decay vector-meson mothers inclusively with Pythia8.
#include <HepMC3/FourVector.h>
#include <HepMC3/GenCrossSection.h>
#include <HepMC3/GenEvent.h>
#include <HepMC3/GenParticle.h>
#include <HepMC3/GenRunInfo.h>
#include <HepMC3/GenVertex.h>
#include <HepMC3/ReaderAscii.h>
#include <HepMC3/WriterAscii.h>

#include <Pythia8/Pythia.h>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

struct Options {
  std::string mode;  // "cepgen" or "estarlight"
  std::string input;
  std::string output;
  int mother_pdg = 0;
  bool pythia8_decay = false;
  bool pythia8_decay_taus = false;
  int seed = 12345;
  long expect_events = -1;
  double xsec_pb = -1.0;
  double xsec_err_pb = 0.0;
};

Options parse_args(int argc, char** argv) {
  Options opt;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::runtime_error("Missing value for " + a);
      return argv[++i];
    };
    if (a == "--mode") opt.mode = next();
    else if (a == "--input") opt.input = next();
    else if (a == "--output") opt.output = next();
    else if (a == "--mother-pdg") opt.mother_pdg = std::stoi(next());
    else if (a == "--pythia8-decay") opt.pythia8_decay = true;
    else if (a == "--pythia8-decay-taus") opt.pythia8_decay_taus = true;
    else if (a == "--seed") opt.seed = std::stoi(next());
    else if (a == "--expect-events") opt.expect_events = std::stol(next());
    else if (a == "--xsec-pb") opt.xsec_pb = std::stod(next());
    else if (a == "--xsec-err-pb") opt.xsec_err_pb = std::stod(next());
    else throw std::runtime_error("Unknown argument: " + a);
  }
  if ((opt.mode != "cepgen" && opt.mode != "estarlight") || opt.input.empty() || opt.output.empty()) {
    throw std::runtime_error(
        "Usage: normalize_hepmc3 --mode <cepgen|estarlight> --input <in.hepmc> --output <out.hepmc> "
        "[--mother-pdg PDG] [--pythia8-decay] [--pythia8-decay-taus] [--seed SEED] "
        "[--expect-events N] [--xsec-pb PB] [--xsec-err-pb ERR]");
  }
  return opt;
}

void normalize_cepgen_event(HepMC3::GenEvent& ev, double xsec_pb_override, double xsec_err_override) {
  int n_beams = 0;
  for (auto& p : ev.particles()) {
    const int st = p->status();
    const bool has_children = (p->end_vertex() != nullptr && !p->end_vertex()->particles_out().empty());
    if (st == -9 || st == 4) {
      p->set_status(4);
      ++n_beams;
    } else if (st == -1 || st == -5 || st == 13) {
      p->set_status(13);
    } else if (st == 1 && !has_children) {
      p->set_status(1);
    } else if (has_children || st == -2 || st == -3 || st == -4 || st == 2) {
      p->set_status(2);
    }
  }
  if (n_beams != 2) {
    throw std::runtime_error("CepGen event does not have exactly 2 status=4 beam particles; found " +
                             std::to_string(n_beams));
  }
  if (xsec_pb_override > 0.0) {
    auto xs = std::make_shared<HepMC3::GenCrossSection>();
    xs->set_cross_section(xsec_pb_override, xsec_err_override);
    ev.set_cross_section(xs);
  }
}

void decay_mother_with_pythia8(Pythia8::Pythia& pythia,
                               const HepMC3::FourVector& mom,
                               int mother_pdg,
                               const HepMC3::GenVertexPtr& decay_vtx,
                               HepMC3::GenEvent& out_ev) {
  pythia.event.reset();
  const double m = std::sqrt(std::max(0.0, mom.e() * mom.e() - mom.px() * mom.px() -
                                               mom.py() * mom.py() - mom.pz() * mom.pz()));
  pythia.event.append(mother_pdg, 23, 0, 0, mom.px(), mom.py(), mom.pz(), mom.e(), m);
  if (!pythia.next()) {
    throw std::runtime_error("Pythia8 failed to decay mother PDG " + std::to_string(mother_pdg));
  }
  // Map Pythia8 particle index -> HepMC3::GenVertexPtr of its decay vertex (index 1 -> decay_vtx)
  std::unordered_map<int, HepMC3::GenParticlePtr> hep_parts;
  for (int i = 2; i < pythia.event.size(); ++i) {
    const auto& pt = pythia.event[i];
    const int st = pt.isFinal() ? 1 : 2;
    auto hp = std::make_shared<HepMC3::GenParticle>(
        HepMC3::FourVector(pt.px(), pt.py(), pt.pz(), pt.e()), pt.id(), st);
    hp->set_generated_mass(pt.m());
    hep_parts[i] = hp;

    const int m1 = pt.mother1();
    if (m1 <= 1) {
      decay_vtx->add_particle_out(hp);
    } else {
      auto parent_it = hep_parts.find(m1);
      if (parent_it == hep_parts.end()) {
        decay_vtx->add_particle_out(hp);
      } else {
        auto pvtx = parent_it->second->end_vertex();
        if (!pvtx) {
          pvtx = std::make_shared<HepMC3::GenVertex>(
              HepMC3::FourVector(pt.xProd(), pt.yProd(), pt.zProd(), pt.tProd()));
          pvtx->add_particle_in(parent_it->second);
          out_ev.add_vertex(pvtx);
        }
        pvtx->add_particle_out(hp);
      }
    }
  }
}

void transform_estarlight_event(const HepMC3::GenEvent& in_ev,
                                HepMC3::GenEvent& out_ev,
                                int mother_pdg,
                                Pythia8::Pythia* pythia,
                                double xsec_pb,
                                double xsec_err_pb) {
  out_ev.set_units(HepMC3::Units::GEV, HepMC3::Units::MM);
  out_ev.set_event_number(in_ev.event_number());
  out_ev.weights() = {1.0};

  HepMC3::ConstGenParticlePtr beam_e, beam_p, scat_e, recoil_p, virt_gamma;
  std::vector<HepMC3::ConstGenParticlePtr> meson_daughters;

  for (const auto& p : in_ev.particles()) {
    if (p->status() == 4 && p->pdg_id() == 11) {
      beam_e = p;
    } else if (p->status() == 4 && (p->pdg_id() == 2212 || p->pdg_id() > 1000000000)) {
      beam_p = p;
    } else if (p->status() == 13 && p->pdg_id() == 22) {
      virt_gamma = p;
    }
  }
  if (!beam_e || !beam_p || !virt_gamma) {
    throw std::runtime_error("Malformed eSTARlight HepMC3 event: missing beam e, beam p, or virtual photon");
  }

  // Scattered electron is the status=1 electron from the beam_e end vertex.
  if (beam_e->end_vertex()) {
    for (const auto& out_p : beam_e->end_vertex()->particles_out()) {
      if (out_p->status() == 1 && out_p->pdg_id() == 11) {
        scat_e = out_p;
        break;
      }
    }
  }
  // Recoil proton and meson daughters come from the ion vertex (beam_p end vertex).
  if (beam_p->end_vertex()) {
    for (const auto& out_p : beam_p->end_vertex()->particles_out()) {
      if (out_p->status() != 1) continue;
      if (!recoil_p && out_p->pdg_id() == beam_p->pdg_id() && out_p->momentum().pz() > 0.5 * beam_p->momentum().pz()) {
        recoil_p = out_p;
      } else {
        meson_daughters.push_back(out_p);
      }
    }
  }
  if (!scat_e || !recoil_p || meson_daughters.empty()) {
    throw std::runtime_error("Malformed eSTARlight event: missing scattered e, recoil p, or meson daughters");
  }

  const HepMC3::FourVector origin(0.0, 0.0, 0.0, 0.0);
  auto v_gamma = std::make_shared<HepMC3::GenVertex>(origin);
  auto v_ion = std::make_shared<HepMC3::GenVertex>(origin);

  auto p_beam_e = std::make_shared<HepMC3::GenParticle>(beam_e->momentum(), beam_e->pdg_id(), 4);
  auto p_gamma = std::make_shared<HepMC3::GenParticle>(virt_gamma->momentum(), 22, 13);
  auto p_scat_e = std::make_shared<HepMC3::GenParticle>(scat_e->momentum(), 11, 1);
  auto p_beam_p = std::make_shared<HepMC3::GenParticle>(beam_p->momentum(), beam_p->pdg_id(), 4);
  auto p_recoil_p = std::make_shared<HepMC3::GenParticle>(recoil_p->momentum(), recoil_p->pdg_id(), 1);

  v_gamma->add_particle_in(p_beam_e);
  v_gamma->add_particle_out(p_gamma);
  v_gamma->add_particle_out(p_scat_e);

  v_ion->add_particle_in(p_beam_p);
  v_ion->add_particle_in(p_gamma);
  v_ion->add_particle_out(p_recoil_p);

  out_ev.add_vertex(v_gamma);
  out_ev.add_vertex(v_ion);

  if (mother_pdg != 0) {
    HepMC3::FourVector vm_mom(0.0, 0.0, 0.0, 0.0);
    for (const auto& d : meson_daughters) {
      vm_mom += d->momentum();
    }
    auto p_vm = std::make_shared<HepMC3::GenParticle>(vm_mom, mother_pdg, 2);
    const double vm_m = std::sqrt(std::max(
        0.0, vm_mom.e() * vm_mom.e() - vm_mom.px() * vm_mom.px() - vm_mom.py() * vm_mom.py() - vm_mom.pz() * vm_mom.pz()));
    p_vm->set_generated_mass(vm_m);
    v_ion->add_particle_out(p_vm);

    auto v_decay = std::make_shared<HepMC3::GenVertex>(origin);
    v_decay->add_particle_in(p_vm);
    out_ev.add_vertex(v_decay);

    if (pythia != nullptr) {
      decay_mother_with_pythia8(*pythia, vm_mom, mother_pdg, v_decay, out_ev);
    } else {
      for (const auto& d : meson_daughters) {
        auto pd = std::make_shared<HepMC3::GenParticle>(d->momentum(), d->pdg_id(), 1);
        v_decay->add_particle_out(pd);
      }
    }
  } else {
    for (const auto& d : meson_daughters) {
      auto pd = std::make_shared<HepMC3::GenParticle>(d->momentum(), d->pdg_id(), 1);
      v_ion->add_particle_out(pd);
    }
  }

  if (xsec_pb > 0.0) {
    auto xs = std::make_shared<HepMC3::GenCrossSection>();
    xs->set_cross_section(xsec_pb, xsec_err_pb);
    out_ev.set_cross_section(xs);
  }
}

}  // namespace

int main(int argc, char** argv) {
  try {
    const Options opt = parse_args(argc, argv);

    std::unique_ptr<Pythia8::Pythia> pythia;
    if (opt.pythia8_decay || opt.pythia8_decay_taus) {
      if (opt.pythia8_decay && opt.mother_pdg == 0) {
        throw std::runtime_error("--pythia8-decay requires --mother-pdg");
      }
      pythia = std::make_unique<Pythia8::Pythia>();
      pythia->readString("ProcessLevel:all = off");
      pythia->readString("Print:quiet = on");
      pythia->readString("Random:setSeed = on");
      pythia->readString("Random:seed = " + std::to_string(opt.seed));
      // Hand off particles with c*tau > 10 mm (K0S, Lambda, pi+-, K+-, mu+-) to Geant4.
      pythia->readString("ParticleDecays:limitTau0 = on");
      pythia->readString("ParticleDecays:tau0Max = 10.0");
      if (opt.mother_pdg != 0) {
        pythia->readString(std::to_string(opt.mother_pdg) + ":mayDecay = on");
      }
      if (opt.pythia8_decay_taus) {
        pythia->readString("15:mayDecay = on");
        pythia->readString("111:mayDecay = on");
        pythia->readString("221:mayDecay = on");
      }
      if (!pythia->init()) {
        throw std::runtime_error("Failed to initialize Pythia8 resonance decayer");
      }
    }

    HepMC3::ReaderAscii reader(opt.input);
    auto run_info = std::make_shared<HepMC3::GenRunInfo>();
    run_info->set_weight_names({"Default"});
    HepMC3::WriterAscii writer(opt.output, run_info);

    long count = 0;
    while (true) {
      HepMC3::GenEvent ev;
      reader.read_event(ev);
      if (reader.failed()) break;

      if (opt.mode == "cepgen") {
        normalize_cepgen_event(ev, opt.xsec_pb, opt.xsec_err_pb);
        if (opt.pythia8_decay_taus && pythia != nullptr) {
          std::vector<HepMC3::GenParticlePtr> undecayed_taus;
          for (const auto& p : ev.particles()) {
            if (std::abs(p->pdg_id()) == 15 && p->status() == 1 &&
                (p->end_vertex() == nullptr || p->end_vertex()->particles_out().empty())) {
              undecayed_taus.push_back(p);
            }
          }
          for (auto& tau_p : undecayed_taus) {
            tau_p->set_status(2);
            auto dvtx = std::make_shared<HepMC3::GenVertex>(HepMC3::FourVector(0.0, 0.0, 0.0, 0.0));
            dvtx->add_particle_in(tau_p);
            ev.add_vertex(dvtx);
            decay_mother_with_pythia8(*pythia, tau_p->momentum(), tau_p->pdg_id(), dvtx, ev);
          }
        }
        ev.set_run_info(run_info);
        writer.write_event(ev);
      } else {
        HepMC3::GenEvent out_ev(run_info);
        transform_estarlight_event(ev, out_ev, opt.mother_pdg, pythia.get(), opt.xsec_pb, opt.xsec_err_pb);
        writer.write_event(out_ev);
      }
      ++count;
    }
    reader.close();
    writer.close();
    if (count == 0) {
      throw std::runtime_error("Zero events read from " + opt.input);
    }
    if (opt.expect_events > 0 && count != opt.expect_events) {
      throw std::runtime_error("Expected " + std::to_string(opt.expect_events) +
                               " events from " + opt.input + ", got " + std::to_string(count));
    }
    std::cout << "Normalized " << count << " events -> " << opt.output << "\n";
    return 0;
  } catch (const std::exception& ex) {
    std::cerr << "ERROR: " << ex.what() << "\n";
    return 1;
  }
}
