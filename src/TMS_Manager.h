#ifndef __TMS_MANAGER_H__
#define __TMS_MANAGER_H__

#include <iostream>
#include <string>
#include "toml.hpp"

// Just a global parameter manager
class TMS_Manager {

  public:
    static TMS_Manager& GetInstance() {
      static TMS_Manager Instance;
      return Instance;
    }

    void SetFileName(std::string file) {
      std::cout << "Setting global edep-sim filename to " << file << std::endl;
      Filename = file;
    };
    std::string GetFileName() { return Filename; };

    // Geometry loading configuration
    bool Get_Geometry_UseGDMLFile() { return _GEOMETRY_UseGDMLFile; };
    std::string Get_Geometry_GDMLFilePath() { return _GEOMETRY_GDMLFilePath; };

    int Get_Reco_MinHits() { return _RECO_MinHits; };

    int Get_Reco_DBSCAN_MinPoints() { return _RECO_DBSCAN_MinPoints; };
    double Get_Reco_DBSCAN_Epsilon() { return _RECO_DBSCAN_Epsilon; };
    int Get_Reco_DBSCAN_PreDBNeighbours() { return _RECO_DBSCAN_PreDBNeighbours; };
    double Get_Reco_DBSCAN_PreDBDistance() { return _RECO_DBSCAN_PreDBDistance; };

    int Get_Reco_HOUGH_MaxHough() { return _RECO_HOUGH_MaxHough; };
    double Get_Reco_HOUGH_MinInterp() { return _RECO_HOUGH_MinInterp; };
    double Get_Reco_HOUGH_MaxInterp() { return _RECO_HOUGH_MaxInterp; };
    double Get_Reco_HOUGH_MinSlope() { return _RECO_HOUGH_MinSlope; };
    double Get_Reco_HOUGH_MaxSlope() { return _RECO_HOUGH_MaxSlope; };
    int Get_Reco_HOUGH_NSlope() { return _RECO_HOUGH_NSlope; };
    int Get_Reco_HOUGH_NInter() { return _RECO_HOUGH_NInter; };
    double Get_Reco_HOUGH_HitMult() { return _RECO_HOUGH_HitMult; };
    double Get_Reco_HOUGH_MergeTracks() { return _RECO_HOUGH_MergeTracks; };
    bool Get_Reco_HOUGH_RunAStar() { return _RECO_HOUGH_RunAStar; };
    bool Get_Reco_HOUGH_FirstCluster() { return _RECO_HOUGH_FirstCluster; };
    double Get_Reco_HOUGH_MinDist() { return _RECO_HOUGH_MinDist; };
    double Get_Reco_HOUGH_ContainmentHalfWidth() { return _RECO_HOUGH_ContainmentHalfWidth; };

    bool Get_Reco_EXTRAPOLATION_Extrapolation() { return _RECO_EXTRAPOLATION_Extrapolation; };
    int Get_Reco_EXTRAPOLATION_ExtrapolateDist() { return _RECO_EXTRAPOLATION_ExtrapolateDist; };
    int Get_Reco_EXTRAPOLATION_ExtrapolateLimit() { return _RECO_EXTRAPOLATION_ExtrapolateLimit; };
    int Get_Reco_EXTRAPOLATION_NumBarsEnd() { return _RECO_EXTRAPOLATION_NumBarsEnd; };
    int Get_Reco_EXTRAPOLATION_NumBarsStart() { return _RECO_EXTRAPOLATION_NumBarsStart; };
    double Get_Reco_EXTRAPOLATION_ContainmentWidthMultiplier() { return _RECO_EXTRAPOLATION_ContainmentWidthMultiplier; };
    double Get_Reco_EXTRAPOLATION_XBarDistanceMultiplier() { return _RECO_EXTRAPOLATION_XBarDistanceMultiplier; };

    int Get_Reco_TRACKMATCH_PlaneLimit() { return _RECO_TRACKMATCH_PlaneLimit; };
    int Get_Reco_TRACKMATCH_BarLimit() { return _RECO_TRACKMATCH_BarLimit; };
    int Get_Reco_TRACKMATCH_TimeLimit() { return _RECO_TRACKMATCH_TimeLimit; };
    int Get_Reco_TRACKMATCH_XTimeLimit() { return _RECO_TRACKMATCH_XTimeLimit; };
    float Get_Reco_TRACKMATCH_YAnchor() { return _RECO_TRACKMATCH_YAnchor; };
    double Get_Reco_TRACKMATCH_TiltAngle() { return _RECO_TRACKMATCH_TiltAngle; };
    float Get_Reco_TRACKMATCH_YDifference() { return _RECO_TRACKMATCH_YDifference; };
    int Get_Reco_TRACKMATCH_DirectionDistance() { return _RECO_TRACKMATCH_DirectionDistance; };

    bool Get_Reco_ASTAR_IsGreedy() { return _RECO_ASTAR_IsGreedy; };
    std::string Get_Reco_ASTAR_CostMetric() { return _RECO_ASTAR_CostMetric; };
    int Get_Reco_ASTAR_MergePlaneGap() { return _RECO_ASTAR_MergePlaneGap; };
    int Get_Reco_ASTAR_MergeBarGap() { return _RECO_ASTAR_MergeBarGap; };

    int Get_Reco_STOPPING_nLastHits() { return _RECO_STOPPING_nLastHits; };
    double Get_Reco_STOPPING_EnergyCut() { return _RECO_STOPPING_EnergyCut; };

    std::string Get_Reco_TrackMethod() { return _RECO_TRACK_METHOD; };
    bool Get_Reco_Clustering() { return _RECO_CLUSTERING; };

    bool Get_Reco_Kalman_Run() { return _RECO_KALMAN_RUN; };
    double Get_Reco_Kalman_Assumed_Charge() { return _RECO_KALMAN_ASSUMED_CHARGE; };


    bool Get_LightWeight_Truth() { return _TRUTH_LIGHTWEIGHT; };
    bool Get_Truth_ReadoutHitTruth() { return _TRUTH_READOUT_HIT_TRUTH; };

    bool Get_Reco_TRACKSMOOTHING_UseTrackSmoothing() { return _RECO_TRACKSMOOTHING_UseTrackSmoothing; };
    std::string Get_Reco_TRACKSMOOTHING_TrackSmoothingStrategy() { return _RECO_TRACKSMOOTHING_TrackSmoothingStrategy; };
    double Get_Reco_TRACKSMOOTHING_MaxYDistanceBetweenUVTransitionPoints() { return _RECO_TRACKSMOOTHING_MaxYDistanceBetweenUVTransitionPoints; };
    double Get_Reco_TRACKSMOOTHING_UncertaintyGoodDirection() { return _RECO_TRACKSMOOTHING_UncertaintyGoodDirection; };
    double Get_Reco_TRACKSMOOTHING_UncertaintyBadDirection() { return _RECO_TRACKSMOOTHING_UncertaintyBadDirection; };
    double Get_Reco_TRACKSMOOTHING_UncertaintyForUVTransitionPoints() { return _RECO_TRACKSMOOTHING_UncertaintyForUVTransitionPoints; };

    bool Get_Reco_TIME_RunTimeSlicer() { return _RECO_TIME_RunTimeSlicer; };
    bool Get_Reco_TIME_RunSimpleTimeSlicer() { return _RECO_TIME_RunSimpleTimeSlicer; };
    double Get_RECO_TIME_TimeSlicerThresholdStart() { return _RECO_TIME_TimeSlicerThresholdStart; };
    double Get_RECO_TIME_TimeSlicerThresholdEnd() { return _RECO_TIME_TimeSlicerThresholdEnd; };
    double Get_RECO_TIME_TimeSlicerSliceUnit() { return _RECO_TIME_TimeSlicerSliceUnit; };
    int Get_RECO_TIME_TimeSlicerEnergyWindowInUnits() { return _RECO_TIME_TimeSlicerEnergyWindowInUnits; };
    int Get_RECO_TIME_TimeSlicerMinimumSliceWidthInUnits() { return _RECO_TIME_TimeSlicerMinimumSliceWidthInUnits; };
    double Get_RECO_TIME_TimeSlicerMaxTime() { return _RECO_TIME_TimeSlicerMaxTime; };
    bool Get_RECO_TIME_PerViewSlicing() { return _RECO_TIME_PerViewSlicing; };
    double Get_RECO_TIME_PerViewThresholdScale() { return _RECO_TIME_PerViewThresholdScale; };
    double Get_RECO_TIME_PerViewMatchToleranceNs() { return _RECO_TIME_PerViewMatchToleranceNs; };
    double Get_RECO_TIME_PerViewMatchZMarginMM() { return _RECO_TIME_PerViewMatchZMarginMM; };
    const std::string &Get_RECO_TIME_PerViewMatching() { return _RECO_TIME_PerViewMatching; };
    int Get_RECO_TIME_PerViewMinCoincidencePlanes() { return _RECO_TIME_PerViewMinCoincidencePlanes; };
    double Get_RECO_TIME_PerViewCoincidenceWindowNs() { return _RECO_TIME_PerViewCoincidenceWindowNs; };
    double Get_RECO_TIME_PerViewCoincidenceDzMM() { return _RECO_TIME_PerViewCoincidenceDzMM; };
    double Get_RECO_TIME_PerViewFiberDelayNsPerMM() { return _RECO_TIME_PerViewFiberDelayNsPerMM; };

    double Get_RECO_SPACEPOINTS_TimingWindow() { return _RECO_SPACEPOINTS_TimingWindow; };
    double Get_RECO_SPACEPOINTS_CorrectedTimingWindow() { return _RECO_SPACEPOINTS_CorrectedTimingWindow; };
    const std::string &Get_RECO_SPACEPOINTS_Pairing() { return _RECO_SPACEPOINTS_Pairing; };
    bool Get_RECO_SPACEPOINTS_PairingFallback() { return _RECO_SPACEPOINTS_PairingFallback; };
    bool Get_RECO_SPACEPOINTS_PairingRequireCrossing() { return _RECO_SPACEPOINTS_PairingRequireCrossing; };
    double Get_RECO_SPACEPOINTS_PairingCrossingSlope() { return _RECO_SPACEPOINTS_PairingCrossingSlope; };
    bool Get_RECO_CLUSTER3D_Enabled() { return _RECO_CLUSTER3D_Enabled; };
    bool Get_RECO_CLUSTER3D_GraphSearch() { return _RECO_CLUSTER3D_GraphSearch; };
    bool Get_RECO_CLUSTER3D_LinkClusters() { return _RECO_CLUSTER3D_LinkClusters; };
    bool Get_RECO_CLUSTER3D_MomentumFromRange() { return _RECO_CLUSTER3D_MomentumFromRange; };
    double Get_RECO_CLUSTER3D_RangeContainmentMarginXY() { return _RECO_CLUSTER3D_RangeContainmentMarginXY; };
    double Get_RECO_CLUSTER3D_RangeContainmentMarginZ() { return _RECO_CLUSTER3D_RangeContainmentMarginZ; };
    double Get_RECO_CLUSTER3D_RangeReseedFactor() { return _RECO_CLUSTER3D_RangeReseedFactor; };
    double Get_RECO_CLUSTER3D_XYTimeSigmaNs() { return _RECO_CLUSTER3D_XYTimeSigmaNs; };
    double Get_RECO_CLUSTER3D_XYTimeGateNSigma() { return _RECO_CLUSTER3D_XYTimeGateNSigma; };
    double Get_RECO_CLUSTER3D_OrphanUpstreamMarginMM() { return _RECO_CLUSTER3D_OrphanUpstreamMarginMM; };
    double Get_RECO_CLUSTER3D_OrphanUpstreamMarginMaxFirstZ() { return _RECO_CLUSTER3D_OrphanUpstreamMarginMaxFirstZ; };
    bool Get_RECO_CLUSTER3D_EnergyRangeFromMomentum() { return _RECO_CLUSTER3D_EnergyRangeFromMomentum; };
    double Get_RECO_CLUSTER3D_ExtendTimeWindowNs() { return _RECO_CLUSTER3D_ExtendTimeWindowNs; };
    double Get_RECO_CLUSTER3D_ExtendMaxDistanceMM() { return _RECO_CLUSTER3D_ExtendMaxDistanceMM; };
    double Get_RECO_CLUSTER3D_ExtendChi2Max() { return _RECO_CLUSTER3D_ExtendChi2Max; };
    bool Get_RECO_CLUSTER3D_CorrectTransitTime() { return _RECO_CLUSTER3D_CorrectTransitTime; };
    double Get_RECO_CLUSTER3D_ExtendMaxResidualMM() { return _RECO_CLUSTER3D_ExtendMaxResidualMM; };
    bool Get_RECO_CLUSTER3D_DumpExtensionCandidates() { return _RECO_CLUSTER3D_DumpExtensionCandidates; };
    double Get_RECO_CLUSTER3D_DumpExtensionReachMM() { return _RECO_CLUSTER3D_DumpExtensionReachMM; };
    bool Get_RECO_CLUSTER3D_ExtendUpstream() { return _RECO_CLUSTER3D_ExtendUpstream; };
    double Get_RECO_CLUSTER3D_WalkTimeGateNSigma() { return _RECO_CLUSTER3D_WalkTimeGateNSigma; };
    double Get_RECO_CLUSTER3D_WalkMaxGapMM() { return _RECO_CLUSTER3D_WalkMaxGapMM; };
    bool Get_RECO_CLUSTER3D_WalkGapLimitOnAccept() { return _RECO_CLUSTER3D_WalkGapLimitOnAccept; };
    double Get_RECO_CLUSTER3D_WalkHitSupportGapMM() { return _RECO_CLUSTER3D_WalkHitSupportGapMM; };
    int Get_RECO_CLUSTER3D_WalkHitSupportMinPlanes() { return _RECO_CLUSTER3D_WalkHitSupportMinPlanes; };
    double Get_RECO_CLUSTER3D_WalkHitSupportWindowMM() { return _RECO_CLUSTER3D_WalkHitSupportWindowMM; };
    double Get_RECO_CLUSTER3D_JumpGapMM() { return _RECO_CLUSTER3D_JumpGapMM; };
    double Get_RECO_CLUSTER3D_JumpMaxDtNs() { return _RECO_CLUSTER3D_JumpMaxDtNs; };
    bool Get_RECO_CLUSTER3D_RefuseOtherTrackHits() { return _RECO_CLUSTER3D_RefuseOtherTrackHits; };
    int Get_RECO_CLUSTER3D_ProtectClusterMinPoints() { return _RECO_CLUSTER3D_ProtectClusterMinPoints; };
    bool Get_RECO_CLUSTER3D_RefuseSecondPass() { return _RECO_CLUSTER3D_RefuseSecondPass; };
    bool Get_RECO_CLUSTER3D_DumpUpstreamCandidates() { return _RECO_CLUSTER3D_DumpUpstreamCandidates; };
    double Get_RECO_CLUSTER3D_DumpUpstreamReachMM() { return _RECO_CLUSTER3D_DumpUpstreamReachMM; };
    double Get_RECO_CLUSTER3D_UpstreamChi2Max() { return _RECO_CLUSTER3D_UpstreamChi2Max; };
    double Get_RECO_CLUSTER3D_UpstreamMaxResidualMM() { return _RECO_CLUSTER3D_UpstreamMaxResidualMM; };
    double Get_RECO_CLUSTER3D_UpstreamTimeWindowNs() { return _RECO_CLUSTER3D_UpstreamTimeWindowNs; };
    double Get_RECO_CLUSTER3D_UpstreamMaxGapMM() { return _RECO_CLUSTER3D_UpstreamMaxGapMM; };

    double Get_RECO_CALIBRATION_EnergyCalibration() { return _RECO_CALIBRATION_EnergyCalibration; };
    
    double Get_FIDUCIAL_TMS_START_X() { return _FIDUCIAL_TMS_START_X; };
    double Get_FIDUCIAL_TMS_START_Y() { return _FIDUCIAL_TMS_START_Y; };
    double Get_FIDUCIAL_TMS_START_Z() { return _FIDUCIAL_TMS_START_Z; };
    double Get_FIDUCIAL_TMS_END_X() { return _FIDUCIAL_TMS_END_X; };
    double Get_FIDUCIAL_TMS_END_Y() { return _FIDUCIAL_TMS_END_Y; };
    double Get_FIDUCIAL_TMS_END_Z() { return _FIDUCIAL_TMS_END_Z; };
    double Get_ACTIVE_LAR_START_X() { return _ACTIVE_LAR_START_X; };
    double Get_ACTIVE_LAR_START_Y() { return _ACTIVE_LAR_START_Y; };
    double Get_ACTIVE_LAR_START_Z() { return _ACTIVE_LAR_START_Z; };
    double Get_ACTIVE_LAR_END_X() { return _ACTIVE_LAR_END_X; };
    double Get_ACTIVE_LAR_END_Y() { return _ACTIVE_LAR_END_Y; };
    double Get_ACTIVE_LAR_END_Z() { return _ACTIVE_LAR_END_Z; };

    double Get_LAR_FIDUCIAL_DOWNSTREAM_Z_CUT() { return _LAR_FIDUCIAL_DOWNSTREAM_Z_CUT; };
    double Get_LAR_FIDUCIAL_XY_CUT() { return _LAR_FIDUCIAL_XY_CUT; };
    double Get_LAR_OUTER_SHELL_THICKNESS() { return _LAR_OUTER_SHELL_THICKNESS; };
    double Get_ND_PHYSICS_MUON_LAR_SHELL_CUT_ENERGY() { return _ND_PHYSICS_MUON_LAR_SHELL_CUT_ENERGY; };

    bool Get_DrawPDF() { return _APPLICATIONS_DrawPDF; };
    int Get_MaximumNEvents() { return _APPLICATIONS_MaximumNEvents; };

    double Get_Geometry_YMIDDLE() { return _GEOMETRY_YMIDDLE; };

    // Volume-name substrings used to walk the geometry tree; see
    // config/TMS_Default_Config.toml [Geometry.VolumeNames] for what each one matches.
    const std::string& Get_GEOMETRY_VOLUME_ModuleLayer() { return _GEOMETRY_VOLUME_ModuleLayer; };
    const std::string& Get_GEOMETRY_VOLUME_ModuleLayerU() { return _GEOMETRY_VOLUME_ModuleLayerU; };
    const std::string& Get_GEOMETRY_VOLUME_ModuleLayerV() { return _GEOMETRY_VOLUME_ModuleLayerV; };
    const std::string& Get_GEOMETRY_VOLUME_ModuleLayerX() { return _GEOMETRY_VOLUME_ModuleLayerX; };
    const std::string& Get_GEOMETRY_VOLUME_ModuleLayerY() { return _GEOMETRY_VOLUME_ModuleLayerY; };
    const std::string& Get_GEOMETRY_VOLUME_Module() { return _GEOMETRY_VOLUME_Module; };
    const std::string& Get_GEOMETRY_VOLUME_ScintLayer() { return _GEOMETRY_VOLUME_ScintLayer; };
    const std::string& Get_GEOMETRY_VOLUME_ScintLayerOrtho() { return _GEOMETRY_VOLUME_ScintLayerOrtho; };
    const std::string& Get_GEOMETRY_VOLUME_ScintLayerParallel() { return _GEOMETRY_VOLUME_ScintLayerParallel; };
    const std::string& Get_GEOMETRY_VOLUME_TopLayer() { return _GEOMETRY_VOLUME_TopLayer; };
    const std::string& Get_GEOMETRY_VOLUME_DetEnclosure() { return _GEOMETRY_VOLUME_DetEnclosure; };
    const std::string& Get_GEOMETRY_VOLUME_TMSVolume() { return _GEOMETRY_VOLUME_TMSVolume; };
    const std::string& Get_GEOMETRY_VOLUME_TMSEDepSimVolume() { return _GEOMETRY_VOLUME_TMSEDepSimVolume; };
    const std::string& Get_GEOMETRY_VOLUME_LArActive() { return _GEOMETRY_VOLUME_LArActive; };

    double Get_Nersc_Spill_Period() { return _NERSC_SPILL_PERIOD; };
    void Set_Nersc_Spill_Period(double value) { _NERSC_SPILL_PERIOD = value; };
    
    std::string Get_GEOMETRY_GitTag() { return _GEOMETRY_git_tag; };
    std::string Get_GEOMETRY_GitBranch() { return _GEOMETRY_git_branch; };
    std::string Get_GEOMETRY_GitCommit() { return _GEOMETRY_git_commit; };
    
    int Get_GEOMETRY_NumberOfScintillatorPlanes() { return _GEOMETRY_NumberOfScintillatorPlanes; };
    int Get_GEOMETRY_NumberOfSteelPlatesThin() { return _GEOMETRY_NumberOfSteelPlatesThin; };
    int Get_GEOMETRY_NumberOfSteelPlatesThick() { return _GEOMETRY_NumberOfSteelPlatesThick; };
    int Get_GEOMETRY_NumberOfSteelPlatesDouble() { return _GEOMETRY_NumberOfSteelPlatesDouble; };

    int Get_Meta_Version_Major() { return _META_version_major; };
    int Get_Meta_Version_Minor() { return _META_version_minor; };
    int Get_Meta_Version_Patch() { return _META_version_patch; };

  private:
    TMS_Manager();
    TMS_Manager(TMS_Manager const &) = delete;
    void operator=(TMS_Manager const &) = delete;
    ~TMS_Manager() {};

    std::string Filename;

    // Geometry loading options
    bool _GEOMETRY_UseGDMLFile;
    std::string _GEOMETRY_GDMLFilePath;

    int _RECO_MinHits;

    int _RECO_DBSCAN_MinPoints;
    double _RECO_DBSCAN_Epsilon;
    int _RECO_DBSCAN_PreDBNeighbours;
    double _RECO_DBSCAN_PreDBDistance;

    int _RECO_HOUGH_MaxHough;
    double _RECO_HOUGH_MinInterp;
    double _RECO_HOUGH_MaxInterp;
    double _RECO_HOUGH_MinSlope;
    double _RECO_HOUGH_MaxSlope;
    double _RECO_HOUGH_NSlope;
    double _RECO_HOUGH_NInter;
    double _RECO_HOUGH_HitMult;
    bool _RECO_HOUGH_MergeTracks;
    bool _RECO_HOUGH_RunAStar;
    bool _RECO_HOUGH_FirstCluster;
    double _RECO_HOUGH_MinDist;
    double _RECO_HOUGH_ContainmentHalfWidth;

    bool _RECO_EXTRAPOLATION_Extrapolation;
    int _RECO_EXTRAPOLATION_ExtrapolateDist;
    int _RECO_EXTRAPOLATION_ExtrapolateLimit;
    int _RECO_EXTRAPOLATION_NumBarsEnd;
    int _RECO_EXTRAPOLATION_NumBarsStart;
    double _RECO_EXTRAPOLATION_ContainmentWidthMultiplier;
    double _RECO_EXTRAPOLATION_XBarDistanceMultiplier;

    int _RECO_TRACKMATCH_PlaneLimit;
    int _RECO_TRACKMATCH_BarLimit;
    int _RECO_TRACKMATCH_TimeLimit;
    int _RECO_TRACKMATCH_XTimeLimit;
    float _RECO_TRACKMATCH_YAnchor;
    double _RECO_TRACKMATCH_TiltAngle;
    float _RECO_TRACKMATCH_YDifference;
    int _RECO_TRACKMATCH_DirectionDistance;

    bool _RECO_TRACKSMOOTHING_UseTrackSmoothing;
    std::string _RECO_TRACKSMOOTHING_TrackSmoothingStrategy;
    double _RECO_TRACKSMOOTHING_MaxYDistanceBetweenUVTransitionPoints;
    double _RECO_TRACKSMOOTHING_UncertaintyGoodDirection;
    double _RECO_TRACKSMOOTHING_UncertaintyBadDirection;
    double _RECO_TRACKSMOOTHING_UncertaintyForUVTransitionPoints;

    bool _RECO_ASTAR_IsGreedy;
    std::string _RECO_ASTAR_CostMetric;
    int _RECO_ASTAR_MergePlaneGap;
    int _RECO_ASTAR_MergeBarGap;

    bool _RECO_STOPPING_nLastHits;
    double _RECO_STOPPING_EnergyCut;

    std::string _RECO_TRACK_METHOD;
    bool _RECO_CLUSTERING;
    
    double _NERSC_SPILL_PERIOD;

    bool _RECO_KALMAN_RUN; // Whether we run Kalman filter or no
    double _RECO_KALMAN_ASSUMED_CHARGE; //set the assumed charge of the track in the kalman filter


    // Lightweight trajectory saving (ignore small trajectories and gammas)
    bool _TRUTH_LIGHTWEIGHT;
    bool _TRUTH_READOUT_HIT_TRUTH;
    
    bool _RECO_TIME_RunTimeSlicer;
    bool _RECO_TIME_RunSimpleTimeSlicer;
    double _RECO_TIME_TimeSlicerThresholdStart;
    double _RECO_TIME_TimeSlicerThresholdEnd;
    double _RECO_TIME_TimeSlicerSliceUnit;
    int _RECO_TIME_TimeSlicerEnergyWindowInUnits;
    int _RECO_TIME_TimeSlicerMinimumSliceWidthInUnits;
    double _RECO_TIME_TimeSlicerMaxTime;
    bool _RECO_TIME_PerViewSlicing;
    double _RECO_TIME_PerViewThresholdScale;
    double _RECO_TIME_PerViewMatchToleranceNs;
    double _RECO_TIME_PerViewMatchZMarginMM;
    std::string _RECO_TIME_PerViewMatching;
    int _RECO_TIME_PerViewMinCoincidencePlanes;
    double _RECO_TIME_PerViewCoincidenceWindowNs;
    double _RECO_TIME_PerViewCoincidenceDzMM;
    double _RECO_TIME_PerViewFiberDelayNsPerMM;

    double _RECO_SPACEPOINTS_TimingWindow;
    double _RECO_SPACEPOINTS_CorrectedTimingWindow;
    std::string _RECO_SPACEPOINTS_Pairing;
    bool _RECO_SPACEPOINTS_PairingFallback;
    bool _RECO_SPACEPOINTS_PairingRequireCrossing;
    double _RECO_SPACEPOINTS_PairingCrossingSlope;
    bool _RECO_CLUSTER3D_Enabled;
    bool _RECO_CLUSTER3D_GraphSearch;
    bool _RECO_CLUSTER3D_LinkClusters;
    bool _RECO_CLUSTER3D_MomentumFromRange;
    double _RECO_CLUSTER3D_RangeContainmentMarginXY;
    double _RECO_CLUSTER3D_RangeContainmentMarginZ;
    double _RECO_CLUSTER3D_RangeReseedFactor;
    double _RECO_CLUSTER3D_XYTimeSigmaNs;
    double _RECO_CLUSTER3D_XYTimeGateNSigma;
    double _RECO_CLUSTER3D_OrphanUpstreamMarginMM;
    double _RECO_CLUSTER3D_OrphanUpstreamMarginMaxFirstZ;
    bool _RECO_CLUSTER3D_EnergyRangeFromMomentum;
    double _RECO_CLUSTER3D_ExtendTimeWindowNs;
    double _RECO_CLUSTER3D_ExtendMaxDistanceMM;
    double _RECO_CLUSTER3D_ExtendChi2Max;
    bool _RECO_CLUSTER3D_CorrectTransitTime;
    double _RECO_CLUSTER3D_ExtendMaxResidualMM;
    bool _RECO_CLUSTER3D_DumpExtensionCandidates;
    double _RECO_CLUSTER3D_DumpExtensionReachMM;
    bool _RECO_CLUSTER3D_ExtendUpstream;
    double _RECO_CLUSTER3D_WalkTimeGateNSigma;
    double _RECO_CLUSTER3D_WalkMaxGapMM;
    bool _RECO_CLUSTER3D_WalkGapLimitOnAccept;
    double _RECO_CLUSTER3D_WalkHitSupportGapMM;
    int _RECO_CLUSTER3D_WalkHitSupportMinPlanes;
    double _RECO_CLUSTER3D_WalkHitSupportWindowMM;
    double _RECO_CLUSTER3D_JumpGapMM;
    double _RECO_CLUSTER3D_JumpMaxDtNs;
    bool _RECO_CLUSTER3D_RefuseOtherTrackHits;
    int _RECO_CLUSTER3D_ProtectClusterMinPoints;
    bool _RECO_CLUSTER3D_RefuseSecondPass;
    bool _RECO_CLUSTER3D_DumpUpstreamCandidates;
    double _RECO_CLUSTER3D_DumpUpstreamReachMM;
    double _RECO_CLUSTER3D_UpstreamChi2Max;
    double _RECO_CLUSTER3D_UpstreamMaxResidualMM;
    double _RECO_CLUSTER3D_UpstreamTimeWindowNs;
    double _RECO_CLUSTER3D_UpstreamMaxGapMM;

    double _RECO_CALIBRATION_EnergyCalibration;
    
    double _FIDUCIAL_TMS_START_X;
    double _FIDUCIAL_TMS_START_Y;
    double _FIDUCIAL_TMS_START_Z;
    double _FIDUCIAL_TMS_END_X;
    double _FIDUCIAL_TMS_END_Y;
    double _FIDUCIAL_TMS_END_Z;
    double _ACTIVE_LAR_START_X;
    double _ACTIVE_LAR_START_Y;
    double _ACTIVE_LAR_START_Z;
    double _ACTIVE_LAR_END_X;
    double _ACTIVE_LAR_END_Y;
    double _ACTIVE_LAR_END_Z;
    
    double _LAR_FIDUCIAL_DOWNSTREAM_Z_CUT;
    double _LAR_FIDUCIAL_XY_CUT;
    double _LAR_OUTER_SHELL_THICKNESS;
    double _ND_PHYSICS_MUON_LAR_SHELL_CUT_ENERGY;

    bool _APPLICATIONS_DrawPDF;
    int _APPLICATIONS_MaximumNEvents;

    double _GEOMETRY_YMIDDLE;

    std::string _GEOMETRY_git_tag;
    std::string _GEOMETRY_git_branch;
    std::string _GEOMETRY_git_commit;
    int _GEOMETRY_NumberOfScintillatorPlanes;
    int _GEOMETRY_NumberOfSteelPlatesThin;
    int _GEOMETRY_NumberOfSteelPlatesThick;
    int _GEOMETRY_NumberOfSteelPlatesDouble;
    int _META_version_major;
    int _META_version_minor;
    int _META_version_patch;

    std::string _GEOMETRY_VOLUME_ModuleLayer;
    std::string _GEOMETRY_VOLUME_ModuleLayerU;
    std::string _GEOMETRY_VOLUME_ModuleLayerV;
    std::string _GEOMETRY_VOLUME_ModuleLayerX;
    std::string _GEOMETRY_VOLUME_ModuleLayerY;
    std::string _GEOMETRY_VOLUME_Module;
    std::string _GEOMETRY_VOLUME_ScintLayer;
    std::string _GEOMETRY_VOLUME_ScintLayerOrtho;
    std::string _GEOMETRY_VOLUME_ScintLayerParallel;
    std::string _GEOMETRY_VOLUME_TopLayer;
    std::string _GEOMETRY_VOLUME_DetEnclosure;
    std::string _GEOMETRY_VOLUME_TMSVolume;
    std::string _GEOMETRY_VOLUME_TMSEDepSimVolume;
    std::string _GEOMETRY_VOLUME_LArActive;
};

#endif
