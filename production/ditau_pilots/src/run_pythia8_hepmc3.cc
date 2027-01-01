// Run Pythia 8.316 from a .cmnd steering card and write HepMC3 ASCII events
// with exact accepted cross section (pb) in GenCrossSection and optional Q2
// window selection computed from the scattered beam electron.
#include <HepMC3/GenCrossSection.h>
#include <HepMC3/GenEvent.h>
#include <HepMC3/GenRunInfo.h>
#include <HepMC3/WriterAscii.h>

#include <Pythia8/Pythia.h>
#include <Pythia8Plugins/HepMC3.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace {

struct Options {
  std::string cmnd;
  std::string output;
  std::string summary_json;
  long events = 1000;
  int seed = 0;
  double q2_min = -1.0;
  double q2_max = -1.0;
};

Options parse_args(int argc, char** argv) {
  Options opt;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::runtime_error("Missing value for " + a);
      return argv[++i];
    };
    if (a == "--cmnd") opt.cmnd = next();
    else if (a == "--output") opt.output = next();
    else if (a == "--summary-json") opt.summary_json = next();
    else if (a == "--events") opt.events = std::stol(next());
    else if (a == "--seed") opt.seed = std::stoi(next());
    else if (a == "--q2-min") opt.q2_min = std::stod(next());
    else if (a == "--q2-max") opt.q2_max = std::stod(next());
    else throw std::runtime_error("Unknown argument: " + a);
  }
  if (opt.cmnd.empty() || opt.output.empty() || opt.events <= 0) {
    throw std::runtime_error(
        "Usage: run_pythia8_hepmc3 --cmnd <card.cmnd> --output <out.hepmc> "
        "[--events N] [--seed SEED] [--q2-min Q2MIN] [--q2-max Q2MAX] [--summary-json out.json]");
  }
  return opt;
}

bool compute_scattered_electron_q2(const Pythia8::Event& ev, double& q2_out, double& w_out) {
  int beam_e = -1;
  int beam_p = -1;
  for (int i = 1; i <= 2 && i < ev.size(); ++i) {
    if (ev[i].id() == 11) beam_e = i;
    if (ev[i].id() == 2212) beam_p = i;
  }
  if (beam_e < 0 || beam_p < 0) return false;

  // Walk the scattered beam electron line or pick highest-energy final-state electron from beam line.
  int cur = beam_e;
  int guard = 0;
  while (cur > 0 && cur < ev.size() && !ev[cur].isFinal() && guard < 64) {
    ++guard;
    const int d1 = ev[cur].daughter1();
    const int d2 = ev[cur].daughter2();
    int next_e = -1;
    if (d1 > 0 && d2 >= d1) {
      for (int d = d1; d <= d2 && d < ev.size(); ++d) {
        if (ev[d].id() == 11) {
          next_e = d;
          break;
        }
      }
    } else if (d1 > 0 && d1 < ev.size() && ev[d1].id() == 11) {
      next_e = d1;
    }
    if (next_e < 0) break;
    cur = next_e;
  }
  if (cur <= 0 || cur >= ev.size() || !ev[cur].isFinal() || ev[cur].id() != 11) {
    double best_pz = 1e99;
    cur = -1;
    for (int i = 3; i < ev.size(); ++i) {
      if (ev[i].isFinal() && ev[i].id() == 11 && ev[i].pz() < best_pz) {
        best_pz = ev[i].pz();
        cur = i;
      }
    }
    if (cur < 0) return false;
  }

  const Pythia8::Vec4 q = ev[beam_e].p() - ev[cur].p();
  q2_out = -q.m2Calc();
  const Pythia8::Vec4 gp = ev[beam_p].p() + q;
  w_out = std::sqrt(std::max(0.0, gp.m2Calc()));
  return std::isfinite(q2_out) && std::isfinite(w_out);
}

}  // namespace

int main(int argc, char** argv) {
  try {
    const Options opt = parse_args(argc, argv);
    Pythia8::Pythia pythia;
    if (!pythia.readFile(opt.cmnd)) {
      throw std::runtime_error("Failed to read Pythia8 card: " + opt.cmnd);
    }
    if (opt.seed > 0) {
      pythia.readString("Random:setSeed = on");
      pythia.readString("Random:seed = " + std::to_string(opt.seed));
    }
    if (!pythia.init()) {
      throw std::runtime_error("Pythia8 initialization failed for " + opt.cmnd);
    }

    HepMC3::Pythia8ToHepMC3 to_hepmc3;
    to_hepmc3.set_print_inconsistency(false);
    auto run_info = std::make_shared<HepMC3::GenRunInfo>();
    run_info->set_weight_names({"Default"});
    HepMC3::WriterAscii writer(opt.output, run_info);

    std::vector<HepMC3::GenEvent> buffered;
    buffered.reserve(static_cast<size_t>(opt.events));

    long accepted = 0;
    long tried = 0;
    const long max_tries = opt.events * 200;
    double q2_min_obs = 1e99, q2_max_obs = -1.0;
    double w_min_obs = 1e99, w_max_obs = -1.0;

    while (accepted < opt.events && tried < max_tries) {
      ++tried;
      if (!pythia.next()) continue;

      double q2 = 0.0, w = 0.0;
      const bool has_kin = compute_scattered_electron_q2(pythia.event, q2, w);
      if ((opt.q2_min >= 0.0 || opt.q2_max >= 0.0) && !has_kin) continue;
      if (opt.q2_min >= 0.0 && q2 < opt.q2_min) continue;
      if (opt.q2_max >= 0.0 && q2 > opt.q2_max) continue;

      if (has_kin) {
        q2_min_obs = std::min(q2_min_obs, q2);
        q2_max_obs = std::max(q2_max_obs, q2);
        w_min_obs = std::min(w_min_obs, w);
        w_max_obs = std::max(w_max_obs, w);
      }

      HepMC3::GenEvent hepmc_evt(run_info);
      to_hepmc3.fill_next_event(pythia, &hepmc_evt, static_cast<int>(accepted));
      buffered.push_back(std::move(hepmc_evt));
      ++accepted;
    }

    if (accepted < opt.events) {
      throw std::runtime_error("Only accepted " + std::to_string(accepted) + " of " +
                               std::to_string(opt.events) + " requested events");
    }

    // Pythia8 sigmaGen() is in mb; 1 mb = 1e9 pb.
    const double sigma_tot_pb = pythia.info.sigmaGen() * 1.0e9;
    const double sigma_err_tot_pb = pythia.info.sigmaErr() * 1.0e9;
    const double eff = static_cast<double>(accepted) / static_cast<double>(pythia.info.nAccepted());
    const double sigma_acc_pb = sigma_tot_pb * eff;
    const double sigma_acc_err_pb =
        std::hypot(sigma_err_tot_pb * eff,
                   sigma_tot_pb * std::sqrt(std::max(0.0, eff * (1.0 - eff) / std::max(1L, pythia.info.nAccepted()))));

    for (auto& ev : buffered) {
      auto xs = std::make_shared<HepMC3::GenCrossSection>();
      xs->set_cross_section(sigma_acc_pb, sigma_acc_err_pb);
      ev.set_cross_section(xs);
      writer.write_event(ev);
    }
    writer.close();

    if (!opt.summary_json.empty()) {
      std::ofstream jf(opt.summary_json);
      jf << std::setprecision(10)
         << "{\n"
         << "  \"accepted_events\": " << accepted << ",\n"
         << "  \"pythia_n_accepted\": " << pythia.info.nAccepted() << ",\n"
         << "  \"filter_efficiency\": " << eff << ",\n"
         << "  \"sigma_gen_pb\": " << sigma_tot_pb << ",\n"
         << "  \"sigma_accepted_pb\": " << sigma_acc_pb << ",\n"
         << "  \"sigma_accepted_err_pb\": " << sigma_acc_err_pb << ",\n"
         << "  \"q2_min_observed_GeV2\": " << (q2_max_obs >= 0.0 ? q2_min_obs : 0.0) << ",\n"
         << "  \"q2_max_observed_GeV2\": " << (q2_max_obs >= 0.0 ? q2_max_obs : 0.0) << ",\n"
         << "  \"w_min_observed_GeV\": " << (w_max_obs >= 0.0 ? w_min_obs : 0.0) << ",\n"
         << "  \"w_max_observed_GeV\": " << (w_max_obs >= 0.0 ? w_max_obs : 0.0) << "\n"
         << "}\n";
    }
    std::cout << "Generated " << accepted << " Pythia8 events (sigma_acc = " << sigma_acc_pb
              << " +- " << sigma_acc_err_pb << " pb) -> " << opt.output << "\n";
    return 0;
  } catch (const std::exception& ex) {
    std::cerr << "ERROR: " << ex.what() << "\n";
    return 1;
  }
}
