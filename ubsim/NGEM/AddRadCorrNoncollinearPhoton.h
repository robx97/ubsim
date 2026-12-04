#ifndef EVGEN_ADD_RADCORR_NONCOLLINEAR_PHOTON_H
#define EVGEN_ADD_RADCORR_NONCOLLINEAR_PHOTON_H

#include <vector>
#include <iostream>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <algorithm>

// ROOT
#include "TRandom3.h"
#include "TLorentzVector.h"
#include "TVector3.h"
#include "TMath.h"

// LArSoft
#include "nusimdata/SimulationBase/MCTruth.h"
#include "nusimdata/SimulationBase/MCParticle.h"

#include "RadCorrNoncollinearPhoton.h"

namespace evgen {

  inline double AddRadCorrNoncollinearPhoton(
    const radcorr::NoncollinearPhoton& model,
    int leptonPdg,
    double deltaE,
    double minAngleDeg,
    bool extrapolate,
    bool forceEmission,
    bool verbose,
    TRandom3& randomGen,
    simb::MCTruth& originalMCTruth,
    simb::MCTruth& newMCTruth,
    bool& radiated
) {
    radiated = false;

    // find the outgoing CC lepton
    int lepton_index = -1;
    if (originalMCTruth.NeutrinoSet() && originalMCTruth.GetNeutrino().CCNC() == simb::kCC &&
        originalMCTruth.GetNeutrino().Nu().PdgCode() == 14) {
      const int lepton_track_id = originalMCTruth.GetNeutrino().Lepton().TrackId();
      for (int i = 0; i < originalMCTruth.NParticles(); ++i) {
        const simb::MCParticle& part = originalMCTruth.GetParticle(i);
        if (part.TrackId() == lepton_track_id && std::abs(part.PdgCode()) == leptonPdg && part.StatusCode() == 1) {
          lepton_index = i;
          break;
        }
      }
    }

    const double minAngleRad = minAngleDeg * TMath::DegToRad();
    double prob = 0.0; // provisional ratio, not a validated emission probability
    double x_sample = 0.0;
    double eta = 0.0;
    if (lepton_index >= 0) {
      const auto& nuInfo = originalMCTruth.GetNeutrino();
      const auto& lepton = originalMCTruth.GetParticle(lepton_index);
      const double Enu = nuInfo.Nu().E();
      const double Emu = lepton.E();
      const double m_lep = lepton.Mass();
      constexpr double M_N = 0.939;
      const double Q2_lepton = 2.0 * M_N * (Enu - Emu);
      unsigned int flags = 0;
      if (std::isfinite(Enu) && Enu > 0.0 &&
          std::isfinite(Q2_lepton) && Q2_lepton >= 0.0) {
        prob = model.CrossSectionRatio(Enu, Q2_lepton, &flags, extrapolate);
      }
      if (verbose) {
        std::cout << "Noncollinear radiation: Enu = " << Enu
                  << " Emu = " << Emu << " Q2lep = " << Q2_lepton
                  << " Ratio = " << prob << " Flags = " << flags << std::endl;
      }
      if (std::isfinite(prob) && prob > 0.0) {
        if (!forceEmission && prob > 1.0)
          throw std::runtime_error("Noncollinear lookup ratio > 1; use forced emission for tests");
        if (forceEmission || randomGen.Uniform(0.0, 1.0) < prob) {
          radiated = radcorr::SampleNoncollinearPhoton(
              Emu, m_lep, deltaE, minAngleRad, randomGen, x_sample, eta);
        }
      }
    }

    if (!radiated) {
      for (int i = 0; i < originalMCTruth.NParticles(); ++i) {
        const simb::MCParticle& particle = originalMCTruth.GetParticle(i);
        simb::MCParticle non_const_particle = simb::MCParticle(particle);
        newMCTruth.Add(non_const_particle);
      }
    } else {
      const simb::MCParticle& lepton = originalMCTruth.GetParticle(lepton_index);
      const double E_tree = lepton.E();
      const double m_lep = lepton.Mass();
      const double x = x_sample;
      const double opening_angle = eta * m_lep / E_tree;

      const double E_lep = x * E_tree;
      const double p_lep = std::sqrt(std::max(0.0, E_lep * E_lep - m_lep * m_lep));
      const double E_gamma = (1.0 - x) * E_tree;

      // angles of the lepton (a) and photon (b) from the jet axis, on opposite sides,
      // with a + b = opening angle and balanced transverse momentum
      const double a = std::atan2(E_gamma * std::sin(opening_angle), p_lep + E_gamma * std::cos(opening_angle));
      const double b = opening_angle - a;

      const TVector3 axis = lepton.Momentum().Vect().Unit();
      const TVector3 e1 = axis.Orthogonal().Unit();
      const TVector3 e2 = axis.Cross(e1);
      const double phi = randomGen.Uniform(0.0, TMath::TwoPi());
      const TVector3 transverse = std::cos(phi) * e1 + std::sin(phi) * e2;

      const TVector3 lep_dir = std::cos(a) * axis + std::sin(a) * transverse;
      const TVector3 gamma_dir = std::cos(b) * axis - std::sin(b) * transverse;
      const TLorentzVector lep_momentum(p_lep * lep_dir, E_lep);
      const TLorentzVector gamma_momentum(E_gamma * gamma_dir, E_gamma);

      int max_track_id = 0;
      for (int i = 0; i < originalMCTruth.NParticles(); ++i) {
        max_track_id = std::max(max_track_id, originalMCTruth.GetParticle(i).TrackId());
      }
      const int radiated_lepton_track_id = max_track_id + 1;
      const int gamma_track_id = max_track_id + 2;

      for (int i = 0; i < originalMCTruth.NParticles(); ++i) {
        const simb::MCParticle& particle = originalMCTruth.GetParticle(i);
        if (i == lepton_index) {
          // tree-level lepton, unchanged except for status 3 (decayed) and its two new daughters
          // track_id, pdg, process, mother, mass, status_code
          simb::MCParticle treeLepton(particle.TrackId(), particle.PdgCode(), particle.Process(), particle.Mother(), particle.Mass(), 3);
          treeLepton.SetPolarization(particle.Polarization());
          treeLepton.SetGvtx(particle.Gvx(), particle.Gvy(), particle.Gvz(), particle.Gvt());
          treeLepton.SetRescatter(particle.Rescatter());
          treeLepton.SetWeight(particle.Weight());
          treeLepton.SetEndProcess(particle.EndProcess());
          for (int i_d = 0; i_d < particle.NumberDaughters(); ++i_d) treeLepton.AddDaughter(particle.Daughter(i_d));
          treeLepton.AddDaughter(radiated_lepton_track_id);
          treeLepton.AddDaughter(gamma_track_id);
          treeLepton.AddTrajectoryPoint(particle.Position(), particle.Momentum());
          newMCTruth.Add(treeLepton);
        } else {
          simb::MCParticle non_const_particle = simb::MCParticle(particle);
          newMCTruth.Add(non_const_particle);
        }
      }

      // the radiated lepton and the photon start at the interaction vertex
      simb::MCParticle radiatedLepton(radiated_lepton_track_id, lepton.PdgCode(), "primary", lepton.TrackId(), m_lep, 1);
      radiatedLepton.SetPolarization(lepton.Polarization());
      radiatedLepton.SetGvtx(lepton.Gvx(), lepton.Gvy(), lepton.Gvz(), lepton.Gvt());
      radiatedLepton.AddTrajectoryPoint(lepton.Position(), lep_momentum);
      newMCTruth.Add(radiatedLepton);

      simb::MCParticle gamma(gamma_track_id, 22, "primary", lepton.TrackId(), 0.0, 1);
      gamma.SetGvtx(lepton.Gvx(), lepton.Gvy(), lepton.Gvz(), lepton.Gvt());
      gamma.SetWeight(forceEmission ? prob : 1.0);
      gamma.AddTrajectoryPoint(lepton.Position(), gamma_momentum);
      newMCTruth.Add(gamma);

      std::cout << "Rad corr: added photon, E_tree = " << E_tree << " GeV, lookup ratio = " << prob << ", x = " << x << ", eta = " << eta
                << ", E_gamma = " << E_gamma << " GeV, opening angle = " << opening_angle * TMath::RadToDeg() << " deg" << std::endl;
      TLorentzVector diff = lepton.Momentum() - lep_momentum - gamma_momentum;
      std::cout << "Rad corr: (tree lepton - radiated lepton - photon) 4-momentum: ("
                << diff.Px() << ", " << diff.Py() << ", " << diff.Pz() << ", " << diff.E() << ")" << std::endl;
    }

    // Copy over the neutrino information
    if (originalMCTruth.NeutrinoSet()) {
    const auto& neutrino = originalMCTruth.GetNeutrino();
    int CCNC = neutrino.CCNC();
    int mode = neutrino.Mode();
    int interactionType = neutrino.InteractionType();
    int target = neutrino.Target();
    int nucleon = neutrino.HitNuc();
    int quark = neutrino.HitQuark();
    double w = neutrino.W();
    double x = neutrino.X();
    double y = neutrino.Y();
    double qsqr = neutrino.QSqr();
    newMCTruth.SetNeutrino(CCNC, mode, interactionType, target, nucleon, quark, w, x, y, qsqr);
    }
    newMCTruth.SetOrigin(originalMCTruth.Origin());

    return prob;
  }

  // In-place convenience wrapper
  inline double AddRadCorrNoncollinearPhoton(
      const radcorr::NoncollinearPhoton& model,
      int leptonPdg, double deltaE, double minAngleDeg,
      bool extrapolate, bool forceEmission, bool verbose,
      TRandom3& randomGen, simb::MCTruth& mcTruth, bool& radiated) {
    simb::MCTruth newTruth;
    const double prob = AddRadCorrNoncollinearPhoton(
        model, leptonPdg, deltaE, minAngleDeg, extrapolate,
        forceEmission, verbose, randomGen, mcTruth, newTruth, radiated);
    if (radiated) mcTruth = newTruth;
    return prob;
  }

} // namespace evgen

#endif // EVGEN_ADD_RADCORR_NONCOLLINEAR_PHOTON_H
