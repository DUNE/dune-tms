#ifndef _TMS_TRUEPARTICLE_H_SEEN_
#define _TMS_TRUEPARTICLE_H_SEEN_

// edep-sim classes for TG4PrimaryParticle
#include "EDepSim/TG4PrimaryVertex.h"
#include "EDepSim/TG4HitSegment.h"

#include "TLorentzVector.h"

#include <iostream>
#include <stdexcept>
#include "TMS_Constants.h"

#include "TMS_Geom.h"

#include <functional>

using IsInsideFunctionType = std::function<bool(TVector3)>;
//using IsInsideFunctionType = bool (TMS_Geom::*InInsideFunction)(Vector3);

constexpr double TMS_INVALID_TRUTH_VALUE = -99999999;

class TMS_TrueParticle {
  public:

    TMS_TrueParticle() :
      RunID(-999),
      VertexID(-999), 
      Parent(-999), 
      TrackId(-999), 
      PDG(-999),
      TrueVisibleEnergy(-999) {
    }

    // Copy over the edep-sim info
    TMS_TrueParticle(TG4PrimaryParticle edep_part) :
      RunID(-999),
      VertexID(-999),
      Parent(-999),
      TrackId(edep_part.GetTrackId()),
      PDG(edep_part.GetPDGCode()),
      TrueVisibleEnergy(-999),
      BirthMomentum(TVector3(edep_part.GetMomentum().Vect())) {
    }

    TMS_TrueParticle(TG4PrimaryParticle edep_part, TG4PrimaryVertex vtx) :
      RunID(-999),
      VertexID(vtx.GetInteractionNumber()),
      Parent(-999),
      TrackId(edep_part.GetTrackId()),
      PDG(edep_part.GetPDGCode()),
      TrueVisibleEnergy(-999),
      BirthMomentum(TVector3(edep_part.GetMomentum().Vect())),
      BirthPosition(TLorentzVector(vtx.GetPosition())) {
    }

    // Same as the 2-arg constructor above, but also records RunID -- needed by
    // TMS_Event::ProcessTG4Event(), which (pre-dating the 2-arg constructor
    // above) still constructs with the run number available at that call site.
    TMS_TrueParticle(TG4PrimaryParticle edep_part, TG4PrimaryVertex vtx, int runID) :
      RunID(runID),
      VertexID(vtx.GetInteractionNumber()),
      Parent(-999),
      TrackId(edep_part.GetTrackId()),
      PDG(edep_part.GetPDGCode()),
      TrueVisibleEnergy(-999),
      BirthMomentum(TVector3(edep_part.GetMomentum().Vect())),
      BirthPosition(TLorentzVector(vtx.GetPosition())) {
      if (VertexID < 0) {
        std::cout<<"Fatal in TMS_TrueParticle: Get a vertex id < 0: "<<VertexID<<std::endl;
        throw std::runtime_error("Fatal in TMS_TrueParticle: Get a vertex id < 0");
      }
    }

    // Construct directly from edep-sim
    TMS_TrueParticle(int ParentVal, int TrackVal, int PDGVal, int VertexIDVal, int RunIDVal) :
      RunID(RunIDVal),
      VertexID(VertexIDVal),
      Parent(ParentVal), 
      TrackId(TrackVal), 
      PDG(PDGVal), 
      TrueVisibleEnergy(-999) {
      if (VertexID < 0) {
        std::cout<<"Fatal: Get a vertex id < 0: "<<VertexID<<std::endl;
        throw std::runtime_error("Fatal: Get a vertex id < 0");
      }
    }

    ~TMS_TrueParticle();

    // Print
    void Print(bool small = false);

    // Add a point in for this true particle
    void AddPoint(TLorentzVector Position, TVector3 Momentum) {
      PositionPoints.emplace_back(TLorentzVector(Position));
      MomentumPoints.emplace_back(TVector3(Momentum));
    }

    void AddPoint(TLorentzVector Position) {
      PositionPoints.emplace_back(TLorentzVector(Position));
    }

    void AddPoint(TLorentzVector Position, TVector3 Momentum, int G4Process, int G4Subprocess)  {
      PositionPoints.emplace_back(TLorentzVector(Position));
      MomentumPoints.emplace_back(TVector3(Momentum));
      Process.emplace_back(G4Process);
      Subprocess.emplace_back(G4Subprocess);
    }

    void SetParent(int num) { Parent = num; };
    void SetTrackId(int num) { TrackId = num; };
    void SetPDG(int num) { PDG = num; };

    int GetPDG() const { return PDG; };
    // Hadronic is anything that isn't electron, muon, tau, or photon
    bool IsHadronic() { return (std::abs(PDG) != 11 && std::abs(PDG) != 13 && std::abs(PDG) != 16 && std::abs(PDG) != 22); };
    bool IsLeptonic() { return !IsHadronic(); };
    int GetParent() const { return Parent; };
    bool IsPrimary() const { return Parent < 0; };
    int GetTrackId() const { return TrackId; };
    int GetVertexID() const { return VertexID; };
    int GetRunID() const { return RunID; };
    double GetTrueVisibleEnergy(bool slice = false) const { if (slice) { return TrueVisibleEnergySlice; } else { return TrueVisibleEnergy; } };
    void SetTrueVisibleEnergy(double energy, bool slice) { if (slice) { TrueVisibleEnergySlice = energy; } else { TrueVisibleEnergy = energy; } };
    int GetNTrueHits(bool slice) const { if (slice) { return NTrueHitsSlice; } else { return NTrueHits; } };
    void SetNTrueHits(int n, bool slice) { if (slice) { NTrueHitsSlice = n; } else { NTrueHits = n; } };

    std::vector<TLorentzVector> &GetPositionPoints() { return PositionPoints; };
    const std::vector<TLorentzVector> &GetPositionPoints() const { return PositionPoints; };
    std::vector<TVector3> &GetMomentumPoints() { return MomentumPoints; };
    const std::vector<TVector3> &GetMomentumPoints() const { return MomentumPoints; };
    std::vector<int> &GetProcessPoints() { return Process; };
    std::vector<int> &GetSubprocessPoints() { return Subprocess; };

    void SetVertexID(int vtx) {
      VertexID = vtx;
    }

    void SetBirthMomentum(TVector3 birthmom) { BirthMomentum = TVector3(birthmom); };
    void SetBirthPosition(TLorentzVector birthpos) { BirthPosition = TLorentzVector(birthpos); };

    void SetDeathMomentum(TVector3 deathmom) { DeathMomentum = TVector3(deathmom); };
    void SetDeathPosition(TLorentzVector deathpos) { DeathPosition = TLorentzVector(deathpos); };

    TVector3       &GetBirthMomentum() { return BirthMomentum; };
    const TVector3 &GetBirthMomentum() const { return BirthMomentum; };
    TLorentzVector GetBirthMomentumAsLorentz() const 
      { auto mom = GetBirthMomentum(); auto en = GetBirthEnergy(); return TLorentzVector(mom.X(), mom.Y(), mom.Z(), en); };
    TLorentzVector &GetBirthPosition() { return BirthPosition; };
    const TLorentzVector &GetBirthPosition() const { return BirthPosition; };

    TVector3       &GetDeathMomentum() { return DeathMomentum; };
    const TVector3 &GetDeathMomentum() const { return DeathMomentum; };
    TLorentzVector &GetDeathPosition() { return DeathPosition; };
    const TLorentzVector &GetDeathPosition() const { return DeathPosition; };

    TVector3       &GetInitialMomentum() { return MomentumPoints.back(); };
    TLorentzVector &GetInitialPoint() { return PositionPoints.back(); };
    
    TLorentzVector GetPositionAtZ(double z, double max_z_dist = 220) const; // About 2 planes in either direction is the max z distance we'll tolerate, 110mm / thick plane
    TLorentzVector GetPositionZIsLArEnd() const { return GetPositionAtZ(TMS_Geom::GetInstance().GetZEndOfLAr()); };
    TLorentzVector GetPositionZIsTMSStart() const { return GetPositionAtZ(TMS_Geom::GetInstance().GetZStartOfTMS()); };
    TLorentzVector GetPositionZIsTMSEnd() const { return GetPositionAtZ(TMS_Geom::GetInstance().GetZEndOfTMS()); };
    TLorentzVector GetPositionEntering(IsInsideFunctionType isInside) const;
    TLorentzVector GetPositionLeaving(IsInsideFunctionType isInside) const;
    TLorentzVector GetPositionEnteringTMS() const { return GetPositionEntering(TMS_Geom::StaticIsInsideTMS); };
    TLorentzVector GetPositionLeavingTMS() const { return GetPositionLeaving(TMS_Geom::StaticIsInsideTMS); };
    TLorentzVector GetPositionEnteringTMSThin() const { return GetPositionEntering(TMS_Geom::StaticIsInsideTMSThin); };
    TLorentzVector GetPositionLeavingTMSThin() const { return GetPositionLeaving(TMS_Geom::StaticIsInsideTMSThin); };
    TLorentzVector GetPositionEnteringTMSFirstTwoModules() const { return GetPositionEntering(TMS_Geom::StaticIsInsideTMSFirstTwoModules); };
    TLorentzVector GetPositionLeavingTMSFirstTwoModules() const { return GetPositionLeaving(TMS_Geom::StaticIsInsideTMSFirstTwoModules); };
    TLorentzVector GetPositionEnteringLAr() const { return GetPositionEntering(TMS_Geom::StaticIsInsideLAr); };
    TLorentzVector GetPositionLeavingLAr() const { return GetPositionLeaving(TMS_Geom::StaticIsInsideLAr); };
    
    std::vector<TVector3> GetPositionPoints(double z_start, double z_end, bool onlyInsideTMS = false) const;
    
    TLorentzVector GetMomentumAtZ(double z, double max_z_dist = 220) const; // About 2 planes in either direction is the max z distance we'll tolerate, 110mm / thick plane
    TLorentzVector GetMomentumZIsLArEnd() const { return GetMomentumAtZ(TMS_Geom::GetInstance().GetZEndOfLAr()); };
    TLorentzVector GetMomentumZIsTMSStart() const { return GetMomentumAtZ(TMS_Geom::GetInstance().GetZStartOfTMS()); };
    TLorentzVector GetMomentumZIsTMSEnd() const { return GetMomentumAtZ(TMS_Geom::GetInstance().GetZEndOfTMS()); };
    
    TLorentzVector GetMomentumEntering(IsInsideFunctionType isInside) const;
	
	// As GetMomentumEntering, but corrected for the energy lost between the volume boundary and the first
    // stored trajectory point inside it. edep-sim stores trajectory points sparsely (often tens of cm apart),
    // so the first point inside can be well past the boundary. The boundary crossing is located on the
    // segment between the last point outside and the first point inside, and kSteelCorrectionMeVPerGCm2 is
    // added back for each g/cm2 of material between the crossing and that point. A particle born inside
    // the volume returns its birth momentum, as GetMomentumEntering does.
    TLorentzVector GetMomentumEnteringSteelCorrected(IsInsideFunctionType isInside) const;
	
    // Momentum where the particle first enters the box [lo, hi]: the stored trajectory points just before and just
    // after the entry are interpolated linearly (momentum and position) at the straight-line crossing of the box
    // surface. A particle born inside returns its first point (gap 0). gapMM: distance between the two points used.
    TLorentzVector GetMomentumAtBoxEntry(const TVector3 &lo, const TVector3 &hi, TLorentzVector *position = nullptr,
                                         double *gapMM = nullptr, int *firstInsideIndex = nullptr) const;
    TLorentzVector GetMomentumLeaving(IsInsideFunctionType isInside) const;
    TLorentzVector GetMomentumEnteringTMS() const { return GetMomentumEntering(TMS_Geom::StaticIsInsideTMS); };
    
	TLorentzVector GetMomentumEnteringTMSSteelCorrected() const { return GetMomentumEnteringSteelCorrected(TMS_Geom::StaticIsInsideTMSMass); };
	
	TLorentzVector GetMomentumLeavingTMS() const { return GetMomentumLeaving(TMS_Geom::StaticIsInsideTMS); };
    TLorentzVector GetMomentumEnteringTMSThin() const { return GetMomentumEntering(TMS_Geom::StaticIsInsideTMSThin); };
    TLorentzVector GetMomentumLeavingTMSThin() const { return GetMomentumLeaving(TMS_Geom::StaticIsInsideTMSThin); };
    TLorentzVector GetMomentumEnteringTMSFirstTwoModules() const { return GetMomentumEntering(TMS_Geom::StaticIsInsideTMSFirstTwoModules); };
    TLorentzVector GetMomentumLeavingTMSFirstTwoModules() const { return GetMomentumLeaving(TMS_Geom::StaticIsInsideTMSFirstTwoModules); };
    TLorentzVector GetMomentumEnteringLAr() const { return GetMomentumEntering(TMS_Geom::StaticIsInsideLAr); };
    TLorentzVector GetMomentumLeavingLAr() const { return GetMomentumLeaving(TMS_Geom::StaticIsInsideLAr); };
    
    bool EntersVolume(IsInsideFunctionType isInside) const;
    
    double GetEnergyFromMomentum(TVector3 momentum) const {
      if (momentum.X() == TMS_INVALID_TRUTH_VALUE &&
          momentum.Y() == TMS_INVALID_TRUTH_VALUE &&
          momentum.Z() == TMS_INVALID_TRUTH_VALUE) {
        return TMS_INVALID_TRUTH_VALUE;
      }
      double mass = TMS_KinConst::GetMass(PDG);
      return sqrt(momentum.Mag2()+mass*mass);
    }

    double GetBirthEnergy() const { 
      return GetEnergyFromMomentum(BirthMomentum);
    }

    double GetDeathEnergy() const { 
      return GetEnergyFromMomentum(DeathMomentum);
    }

  private:
    int RunID;
    int VertexID;
    int Parent;
    int TrackId;
    int PDG;
    double TrueVisibleEnergy;
    int NTrueHits;
    double TrueVisibleEnergySlice;
    int NTrueHitsSlice;

    std::vector<TLorentzVector> PositionPoints;
    std::vector<TVector3> MomentumPoints;
    std::vector<int> Process;
    std::vector<int> Subprocess;

    TVector3 BirthMomentum{TMS_INVALID_TRUTH_VALUE, TMS_INVALID_TRUTH_VALUE,
                           TMS_INVALID_TRUTH_VALUE};
    TLorentzVector BirthPosition{TMS_INVALID_TRUTH_VALUE, TMS_INVALID_TRUTH_VALUE,
                                 TMS_INVALID_TRUTH_VALUE, TMS_INVALID_TRUTH_VALUE};

    TVector3 DeathMomentum{TMS_INVALID_TRUTH_VALUE, TMS_INVALID_TRUTH_VALUE,
                           TMS_INVALID_TRUTH_VALUE};
    TLorentzVector DeathPosition{TMS_INVALID_TRUTH_VALUE, TMS_INVALID_TRUTH_VALUE,
                                 TMS_INVALID_TRUTH_VALUE, TMS_INVALID_TRUTH_VALUE};
};

#endif
