#include "TMS_Manager.h"

#include <stdexcept>

TMS_Manager::TMS_Manager() {

  if (!std::getenv("TMS_DIR")) {
    std::cerr << "Need ${TMS_DIR} environment set for reconstruction, please export TMS_DIR" << std::endl;
    throw std::runtime_error("TMS_DIR environment variable not set");
  }

  std::string filename;
  if (std::getenv("TMS_TOML") != NULL) filename = std::string(std::getenv("TMS_TOML"));
  else filename = std::string(std::getenv("TMS_DIR"))+"/config/TMS_Default_Config.toml";

  std::cout << "Creating TMS Manager instance using TOML: " << filename << std::endl;

  // Read the TOML file
  const auto data = toml::parse(filename);

  // Geometry configuration (optional; keep backward compatibility with older TOMLs)
  _GEOMETRY_UseGDMLFile = false;
  _GEOMETRY_GDMLFilePath = "";
  try {
    _GEOMETRY_UseGDMLFile = toml::find<bool>(data, "Geometry", "UseGDMLFile");
    _GEOMETRY_GDMLFilePath = toml::find<std::string>(data, "Geometry", "GDMLFilePath");
  } catch (const std::out_of_range &) {
    // Missing Geometry.UseGDMLFile/GDMLFilePath keys; leave defaults. A type
    // mismatch (toml::type_error, a sibling of std::out_of_range, not a
    // subclass) is a real misconfiguration and is deliberately NOT caught
    // here, so it propagates and fails loudly instead of silently reverting
    // to defaults.
  }

  // The minimum hits needed to run reconstruction in a TMS event
  _RECO_MinHits = toml::find<int>(data, "Recon", "MinHits");
  
  _RECO_TIME_RunTimeSlicer = toml::find<bool>(data, "Recon", "Time", "RunTimeSlicer");
  _RECO_TIME_RunSimpleTimeSlicer = toml::find<bool>(data, "Recon", "Time", "RunSimpleTimeSlicer");
  _RECO_TIME_TimeSlicerThresholdStart = toml::find<double>(data, "Recon", "Time", "TimeSlicerThresholdStart");
  _RECO_TIME_TimeSlicerThresholdEnd = toml::find<double>(data, "Recon", "Time", "TimeSlicerThresholdEnd");
  _RECO_TIME_TimeSlicerSliceUnit = toml::find<double>(data, "Recon", "Time", "SliceUnit");
  _RECO_TIME_TimeSlicerEnergyWindowInUnits = toml::find<int>(data, "Recon", "Time", "TimeSlicerEnergyWindowInUnits");
  _RECO_TIME_TimeSlicerMinimumSliceWidthInUnits = toml::find<int>(data, "Recon", "Time", "TimeSlicerMinimumSliceWidthInUnits");
  _RECO_TIME_TimeSlicerMaxTime = toml::find<double>(data, "Recon", "Time", "TimeSlicerMaxTime");
  // Per-view slicing keys are optional so that older config files keep working (defaults = on / tuned values).
  _RECO_TIME_PerViewSlicing = toml::find_or<bool>(data, "Recon", "Time", "PerViewSlicing", true);
  _RECO_TIME_PerViewThresholdScale = toml::find_or<double>(data, "Recon", "Time", "PerViewThresholdScale", 0.0);
  _RECO_TIME_PerViewMatchToleranceNs = toml::find_or<double>(data, "Recon", "Time", "PerViewMatchToleranceNs", 40.0);
  _RECO_TIME_PerViewMatchZMarginMM = toml::find_or<double>(data, "Recon", "Time", "PerViewMatchZMarginMM", 200.0);
  // toml11's find_or returns strings by reference (to the table entry or to the
  // default), so the default must be a named variable, not a temporary from a literal.
  const std::string defaultPerViewMatching = "Coincidence";
  _RECO_TIME_PerViewMatching = toml::find_or(data, "Recon", "Time", "PerViewMatching", defaultPerViewMatching);
  if (_RECO_TIME_PerViewMatching != "Coincidence" && _RECO_TIME_PerViewMatching != "BestOverlap" &&
      _RECO_TIME_PerViewMatching != "MutualOverlap")
    throw std::runtime_error("Recon.Time.PerViewMatching must be Coincidence, BestOverlap or MutualOverlap, not " +
                             _RECO_TIME_PerViewMatching);
  _RECO_TIME_PerViewMinCoincidencePlanes = toml::find_or<int>(data, "Recon", "Time", "PerViewMinCoincidencePlanes", 3);
  _RECO_TIME_PerViewCoincidenceWindowNs = toml::find_or<double>(data, "Recon", "Time", "PerViewCoincidenceWindowNs", 10.0);
  _RECO_TIME_PerViewCoincidenceDzMM = toml::find_or<double>(data, "Recon", "Time", "PerViewCoincidenceDzMM", 200.0);
  _RECO_TIME_PerViewFiberDelayNsPerMM = toml::find_or<double>(data, "Recon", "Time", "PerViewFiberDelayNsPerMM", 0.009);

  // Optional, like the per-view slicing keys, so that config files that predate [Recon.SpacePoints] keep working
  // (the defaults are the values in config/TMS_Default_Config.toml).
  _RECO_SPACEPOINTS_TimingWindow = toml::find_or<double>(data, "Recon", "SpacePoints", "TimingWindow", 30.0);
  _RECO_SPACEPOINTS_CorrectedTimingWindow =
      toml::find_or<double>(data, "Recon", "SpacePoints", "CorrectedTimingWindow", 0.0);
  const std::string defaultSpacePointPairing = "NearestY";
  _RECO_SPACEPOINTS_Pairing = toml::find_or(data, "Recon", "SpacePoints", "Pairing", defaultSpacePointPairing);
  _RECO_SPACEPOINTS_PairingFallback = toml::find_or<bool>(data, "Recon", "SpacePoints", "PairingFallback", true);
  // Optional, so older config files keep working (default on).
  _RECO_SPACEPOINTS_PairingRequireCrossing =
      toml::find_or<bool>(data, "Recon", "SpacePoints", "PairingRequireCrossing", true);
  _RECO_SPACEPOINTS_PairingCrossingSlope =
      toml::find_or<double>(data, "Recon", "SpacePoints", "PairingCrossingSlope", 1.0);
  // [Recon.Cluster3D] is optional (config files that predate it keep working, with Cluster3D off); the defaults
  // are the values in config/TMS_Default_Config.toml.
  _RECO_CLUSTER3D_Enabled = toml::find_or<bool>(data, "Recon", "Cluster3D", "Enabled", false);
  _RECO_CLUSTER3D_GraphSearch = toml::find_or<bool>(data, "Recon", "Cluster3D", "GraphSearch", false);
  _RECO_CLUSTER3D_LinkClusters = toml::find_or<bool>(data, "Recon", "Cluster3D", "LinkClusters", false);
  _RECO_CLUSTER3D_MomentumFromRange = toml::find_or<bool>(data, "Recon", "Cluster3D", "MomentumFromRange", false);
  _RECO_CLUSTER3D_RangeContainmentMarginXY = toml::find_or<double>(data, "Recon", "Cluster3D", "RangeContainmentMarginXY", 100.0);
  _RECO_CLUSTER3D_RangeContainmentMarginZ = toml::find_or<double>(data, "Recon", "Cluster3D", "RangeContainmentMarginZ", 100.0);
  _RECO_CLUSTER3D_RangeReseedFactor = toml::find_or<double>(data, "Recon", "Cluster3D", "RangeReseedFactor", 1.5);
  _RECO_CLUSTER3D_XYTimeSigmaNs = toml::find_or<double>(data, "Recon", "Cluster3D", "XYTimeSigmaNs", 3.7);
  _RECO_CLUSTER3D_XYTimeGateNSigma = toml::find_or<double>(data, "Recon", "Cluster3D", "XYTimeGateNSigma", 2.0);
  // Optional, so older config files keep working (the defaults are the Follower::Config defaults: off).
  _RECO_CLUSTER3D_OrphanUpstreamMarginMM = toml::find_or<double>(data, "Recon", "Cluster3D", "OrphanUpstreamMarginMM", -1.0);
  _RECO_CLUSTER3D_OrphanUpstreamMarginMaxFirstZ =
      toml::find_or<double>(data, "Recon", "Cluster3D", "OrphanUpstreamMarginMaxFirstZ", 0.0);
  // Optional; a config without the key keeps the old straight-line EnergyRange.
  _RECO_CLUSTER3D_EnergyRangeFromMomentum =
      toml::find_or<bool>(data, "Recon", "Cluster3D", "EnergyRangeFromMomentum", false);
  _RECO_CLUSTER3D_ExtendTimeWindowNs = toml::find_or<double>(data, "Recon", "Cluster3D", "ExtendTimeWindowNs", 20.0);
  _RECO_CLUSTER3D_ExtendMaxDistanceMM = toml::find_or<double>(data, "Recon", "Cluster3D", "ExtendMaxDistanceMM", 0.0);
  _RECO_CLUSTER3D_ExtendChi2Max = toml::find_or<double>(data, "Recon", "Cluster3D", "ExtendChi2Max", 25.0);
  _RECO_CLUSTER3D_CorrectTransitTime = toml::find_or<bool>(data, "Recon", "Cluster3D", "CorrectTransitTime", false);
  _RECO_CLUSTER3D_ExtendMaxResidualMM = toml::find_or<double>(data, "Recon", "Cluster3D", "ExtendMaxResidualMM", 0.0);
  _RECO_CLUSTER3D_DumpExtensionCandidates = toml::find_or<bool>(data, "Recon", "Cluster3D", "DumpExtensionCandidates", false);
  _RECO_CLUSTER3D_DumpExtensionReachMM = toml::find_or<double>(data, "Recon", "Cluster3D", "DumpExtensionReachMM", 1500.0);
  _RECO_CLUSTER3D_ExtendUpstream = toml::find_or<bool>(data, "Recon", "Cluster3D", "ExtendUpstream", false);
  // Forward-walk time gate (TMS_KalmanFollower::Config::TimeGateNSigma; 0 = time only ranks) and gap limit
  // (Config::MaxGapMM). Defaults = the library defaults.
  _RECO_CLUSTER3D_WalkTimeGateNSigma = toml::find_or<double>(data, "Recon", "Cluster3D", "WalkTimeGateNSigma", 0.0);
  _RECO_CLUSTER3D_WalkMaxGapMM = toml::find_or<double>(data, "Recon", "Cluster3D", "WalkMaxGapMM", 1000.0);
  _RECO_CLUSTER3D_WalkGapLimitOnAccept = toml::find_or<bool>(data, "Recon", "Cluster3D", "WalkGapLimitOnAccept", false);
  _RECO_CLUSTER3D_WalkHitSupportGapMM = toml::find_or<double>(data, "Recon", "Cluster3D", "WalkHitSupportGapMM", 0.0);
  _RECO_CLUSTER3D_WalkHitSupportMinPlanes = toml::find_or<int>(data, "Recon", "Cluster3D", "WalkHitSupportMinPlanes", 2);
  _RECO_CLUSTER3D_WalkHitSupportWindowMM = toml::find_or<double>(data, "Recon", "Cluster3D", "WalkHitSupportWindowMM", 108.0);
  _RECO_CLUSTER3D_JumpGapMM = toml::find_or<double>(data, "Recon", "Cluster3D", "JumpGapMM", 0.0);
  _RECO_CLUSTER3D_JumpMaxDtNs = toml::find_or<double>(data, "Recon", "Cluster3D", "JumpMaxDtNs", 10.0);
  _RECO_CLUSTER3D_RefuseOtherTrackHits = toml::find_or<bool>(data, "Recon", "Cluster3D", "RefuseOtherTrackHits", false);
  _RECO_CLUSTER3D_ProtectClusterMinPoints = toml::find_or<int>(data, "Recon", "Cluster3D", "ProtectClusterMinPoints", 10);
  _RECO_CLUSTER3D_RefuseSecondPass = toml::find_or<bool>(data, "Recon", "Cluster3D", "RefuseSecondPass", false);
  _RECO_CLUSTER3D_DumpUpstreamCandidates = toml::find_or<bool>(data, "Recon", "Cluster3D", "DumpUpstreamCandidates", false);
  _RECO_CLUSTER3D_DumpUpstreamReachMM = toml::find_or<double>(data, "Recon", "Cluster3D", "DumpUpstreamReachMM", 1500.0);
  _RECO_CLUSTER3D_UpstreamChi2Max = toml::find_or<double>(data, "Recon", "Cluster3D", "UpstreamChi2Max", 25.0);
  _RECO_CLUSTER3D_UpstreamMaxResidualMM = toml::find_or<double>(data, "Recon", "Cluster3D", "UpstreamMaxResidualMM", 0.0);
  _RECO_CLUSTER3D_UpstreamTimeWindowNs = toml::find_or<double>(data, "Recon", "Cluster3D", "UpstreamTimeWindowNs", 20.0);
  _RECO_CLUSTER3D_UpstreamMaxGapMM = toml::find_or<double>(data, "Recon", "Cluster3D", "UpstreamMaxGapMM", 400.0);

  _RECO_TRACKSMOOTHING_UseTrackSmoothing = toml::find<bool>(data, "Recon", "TrackSmoothing", "UseTrackSmoothing");
  _RECO_TRACKSMOOTHING_TrackSmoothingStrategy = toml::find<std::string>(data, "Recon", "TrackSmoothing", "TrackSmoothingStrategy");
  _RECO_TRACKSMOOTHING_MaxYDistanceBetweenUVTransitionPoints =
        toml::find<double>(data, "Recon", "TrackSmoothing", "MaxYDistanceBetweenUVTransitionPoints");
  _RECO_TRACKSMOOTHING_UncertaintyGoodDirection = toml::find<double>(data, "Recon", "TrackSmoothing", "UncertaintyGoodDirection");
  _RECO_TRACKSMOOTHING_UncertaintyBadDirection = toml::find<double>(data, "Recon", "TrackSmoothing", "UncertaintyBadDirection");
  _RECO_TRACKSMOOTHING_UncertaintyForUVTransitionPoints = toml::find<double>(data, "Recon", "TrackSmoothing", "UncertaintyForUVTransitionPoints");

  _RECO_DBSCAN_MinPoints = toml::find<int>(data, "Recon", "DBSCAN", "MinPoints");
  _RECO_DBSCAN_Epsilon = toml::find<double>(data, "Recon", "DBSCAN", "Epsilon");
  _RECO_DBSCAN_PreDBNeighbours = toml::find<int>(data, "Recon", "DBSCAN", "PreDBNeighbours");
  _RECO_DBSCAN_PreDBDistance = toml::find<double>(data, "Recon", "DBSCAN", "PreDBDistance");

  _RECO_HOUGH_MaxHough = toml::find<int>(data, "Recon", "Hough", "MaxTrans");
  _RECO_HOUGH_MinInterp = toml::find<double>(data, "Recon", "Hough", "MinInter");
  _RECO_HOUGH_MaxInterp = toml::find<double>(data, "Recon", "Hough", "MaxInter");
  _RECO_HOUGH_MinSlope = toml::find<double>(data, "Recon", "Hough", "MinSlope");
  _RECO_HOUGH_MaxSlope = toml::find<double>(data, "Recon", "Hough", "MaxSlope");
  _RECO_HOUGH_NSlope = toml::find<int>(data, "Recon", "Hough", "NSlope");
  _RECO_HOUGH_NInter = toml::find<int>(data, "Recon", "Hough", "NInter");
  _RECO_HOUGH_HitMult = toml::find<double>(data, "Recon", "Hough", "HitMult");
  _RECO_HOUGH_MergeTracks = toml::find<bool>(data, "Recon", "Hough", "MergeTracks");
  _RECO_HOUGH_RunAStar = toml::find<bool>(data, "Recon", "Hough", "RunAStarCleanup");
  _RECO_HOUGH_FirstCluster = toml::find<bool>(data, "Recon", "Hough", "FirstCluster");
  _RECO_HOUGH_MinDist = toml::find<double>(data, "Recon", "Hough", "MinDist");
  _RECO_HOUGH_ContainmentHalfWidth = toml::find<double>(data, "Recon", "Hough", "ContainmentHalfWidth");

  _RECO_EXTRAPOLATION_Extrapolation = toml::find<bool>(data, "Recon", "Extrapolation", "Extrapolation");
  _RECO_EXTRAPOLATION_ExtrapolateDist = toml::find<int>(data, "Recon", "Extrapolation", "ExtrapolateDist");
  _RECO_EXTRAPOLATION_ExtrapolateLimit = toml::find<int>(data, "Recon", "Extrapolation", "ExtrapolateLimit");
  _RECO_EXTRAPOLATION_NumBarsEnd = toml::find<int>(data, "Recon", "Extrapolation", "NumBarsEnd");
  _RECO_EXTRAPOLATION_NumBarsStart = toml::find<int>(data, "Recon", "Extrapolation", "NumBarsStart");
  _RECO_EXTRAPOLATION_ContainmentWidthMultiplier = toml::find<double>(data, "Recon", "Extrapolation", "ContainmentWidthMultiplier");
  _RECO_EXTRAPOLATION_XBarDistanceMultiplier = toml::find<double>(data, "Recon", "Extrapolation", "XBarDistanceMultiplier");

  if (_RECO_HOUGH_ContainmentHalfWidth < 0.5) {
    throw std::runtime_error("Recon.Hough.ContainmentHalfWidth must be at least 0.5");
  }
  if (_RECO_EXTRAPOLATION_ContainmentWidthMultiplier <= 0.0) {
    throw std::runtime_error("Recon.Extrapolation.ContainmentWidthMultiplier must be positive");
  }

  _RECO_TRACKMATCH_PlaneLimit = toml::find<int>(data, "Recon", "TrackMatch3D", "PlaneLimit");
  _RECO_TRACKMATCH_BarLimit = toml::find<int>(data, "Recon", "TrackMatch3D", "BarLimit");
  _RECO_TRACKMATCH_TimeLimit = toml::find<int>(data, "Recon", "TrackMatch3D", "TimeLimit");
  _RECO_TRACKMATCH_XTimeLimit = toml::find<int>(data, "Recon", "TrackMatch3D", "XTimeLimit");
  _RECO_TRACKMATCH_YAnchor = toml::find<float>(data, "Recon", "TrackMatch3D", "YAnchor");
  _RECO_TRACKMATCH_TiltAngle = toml::find<double>(data, "Recon", "TrackMatch3D", "TiltAngle");
  _RECO_TRACKMATCH_YDifference = toml::find<float>(data, "Recon", "TrackMatch3D", "YDifference");
  _RECO_TRACKMATCH_DirectionDistance = toml::find<int>(data, "Recon", "TrackMatch3D", "DirectionDistance");

  _RECO_ASTAR_IsGreedy = toml::find<bool> (data, "Recon", "AStar", "IsGreedy");
  _RECO_ASTAR_CostMetric = toml::find<std::string> (data, "Recon", "AStar", "CostMetric");
  _RECO_ASTAR_MergePlaneGap = toml::find<int>(data, "Recon", "AStar", "MergePlaneGap");
  _RECO_ASTAR_MergeBarGap = toml::find<int>(data, "Recon", "AStar", "MergeBarGap");

  _RECO_STOPPING_nLastHits = toml::find<int>(data, "Recon", "Stopping", "nLastHits");
  _RECO_STOPPING_EnergyCut = toml::find<double>(data, "Recon", "Stopping", "EnergyCut");

  _RECO_TRACK_METHOD  = toml::find<std::string>(data, "Recon", "TrackMethod");
  _RECO_CLUSTERING    = toml::find<bool>  (data, "Recon", "Clustering");

  _RECO_KALMAN_RUN = toml::find<bool>(data, "Recon", "Kalman", "Run");
  _RECO_KALMAN_ASSUMED_CHARGE = toml::find<double>(data, "Recon", "Kalman", "Assumed_Charge");

  
  _RECO_CALIBRATION_EnergyCalibration = toml::find<double>  (data, "Recon", "Calibration", "EnergyCalibration");
  
  _GEOMETRY_YMIDDLE = toml::find<double>(data, "Geometry", "YBarMiddle");

  // [Geometry.VolumeNames] is new as of the geometry-survey restructuring -- an older
  // or hand-trimmed TOML config won't have it. toml::find() would throw a low-level
  // toml11 parse/lookup exception here that gives no hint what's actually wrong, so
  // catch it and rethrow something a user can act on.
  try {
    _GEOMETRY_VOLUME_ModuleLayer = toml::find<std::string>(data, "Geometry", "VolumeNames", "ModuleLayer");
    _GEOMETRY_VOLUME_ModuleLayerU = toml::find<std::string>(data, "Geometry", "VolumeNames", "ModuleLayerU");
    _GEOMETRY_VOLUME_ModuleLayerV = toml::find<std::string>(data, "Geometry", "VolumeNames", "ModuleLayerV");
    _GEOMETRY_VOLUME_ModuleLayerX = toml::find<std::string>(data, "Geometry", "VolumeNames", "ModuleLayerX");
    _GEOMETRY_VOLUME_ModuleLayerY = toml::find<std::string>(data, "Geometry", "VolumeNames", "ModuleLayerY");
    _GEOMETRY_VOLUME_Module = toml::find<std::string>(data, "Geometry", "VolumeNames", "Module");
    _GEOMETRY_VOLUME_ScintLayer = toml::find<std::string>(data, "Geometry", "VolumeNames", "ScintLayer");
    _GEOMETRY_VOLUME_ScintLayerOrtho = toml::find<std::string>(data, "Geometry", "VolumeNames", "ScintLayerOrtho");
    _GEOMETRY_VOLUME_ScintLayerParallel = toml::find<std::string>(data, "Geometry", "VolumeNames", "ScintLayerParallel");
    _GEOMETRY_VOLUME_TopLayer = toml::find<std::string>(data, "Geometry", "VolumeNames", "TopLayer");
    _GEOMETRY_VOLUME_DetEnclosure = toml::find<std::string>(data, "Geometry", "VolumeNames", "DetEnclosure");
    _GEOMETRY_VOLUME_TMSVolume = toml::find<std::string>(data, "Geometry", "VolumeNames", "TMSVolume");
    _GEOMETRY_VOLUME_TMSEDepSimVolume = toml::find<std::string>(data, "Geometry", "VolumeNames", "TMSEDepSimVolume");
    _GEOMETRY_VOLUME_LArActive = toml::find<std::string>(data, "Geometry", "VolumeNames", "LArActive");
  } catch (const toml::exception &e) {
    throw std::runtime_error(
        "TMS_Manager: config '" + filename + "' is missing (or has a malformed) "
        "[Geometry.VolumeNames] section. This section was added by the geometry-survey "
        "restructuring -- copy it from config/TMS_Default_Config.toml into your config. "
        "Underlying error: " + std::string(e.what()));
  }

  _FIDUCIAL_TMS_START_X = toml::find<double>(data, "Fiducial", "TMS", "Start", "X");
  _FIDUCIAL_TMS_START_Y = toml::find<double>(data, "Fiducial", "TMS", "Start", "Y");
  _FIDUCIAL_TMS_START_Z = toml::find<double>(data, "Fiducial", "TMS", "Start", "Z");
  _FIDUCIAL_TMS_END_X = toml::find<double>(data, "Fiducial", "TMS", "End", "X");
  _FIDUCIAL_TMS_END_Y = toml::find<double>(data, "Fiducial", "TMS", "End", "Y");
  _FIDUCIAL_TMS_END_Z = toml::find<double>(data, "Fiducial", "TMS", "End", "Z");
  _ACTIVE_LAR_START_X = toml::find<double>(data, "Active", "LAr", "Start", "X");
  _ACTIVE_LAR_START_Y = toml::find<double>(data, "Active", "LAr", "Start", "Y");
  _ACTIVE_LAR_START_Z = toml::find<double>(data, "Active", "LAr", "Start", "Z");
  _ACTIVE_LAR_END_X = toml::find<double>(data, "Active", "LAr", "End", "X");
  _ACTIVE_LAR_END_Y = toml::find<double>(data, "Active", "LAr", "End", "Y");
  _ACTIVE_LAR_END_Z = toml::find<double>(data, "Active", "LAr", "End", "Z");
  
  _LAR_FIDUCIAL_DOWNSTREAM_Z_CUT = toml::find<double>(data, "Fiducial", "LAr", "DownstreamZCut");
  _LAR_FIDUCIAL_XY_CUT = toml::find<double>(data, "Fiducial", "LAr", "XYCut");
  _LAR_OUTER_SHELL_THICKNESS = toml::find<double>(data, "Fiducial", "LAr", "OuterShellThickness");
  _ND_PHYSICS_MUON_LAR_SHELL_CUT_ENERGY = toml::find<double>(data, "Fiducial", "LAr", "CutEnergy");

  _TRUTH_LIGHTWEIGHT = toml::find<bool> (data, "Truth", "LightWeight");
  // Optional so that older config files keep working (default off).
  _TRUTH_READOUT_HIT_TRUTH = toml::find_or<bool>(data, "Truth", "ReadoutHitTruth", false);

  _APPLICATIONS_DrawPDF =  toml::find<bool> (data, "Applications", "DrawPDF");
  
  _APPLICATIONS_MaximumNEvents = toml::find<int>(data, "Applications", "MaximumNEvents");
  
  _NERSC_SPILL_PERIOD = 1.2e9;

  _GEOMETRY_git_tag = toml::find<std::string>(data, "Geometry", "GitTag");
  _GEOMETRY_git_branch = toml::find<std::string>(data, "Geometry", "GitBranch");
  _GEOMETRY_git_commit = toml::find<std::string>(data, "Geometry", "GitCommit");
  _GEOMETRY_NumberOfScintillatorPlanes = toml::find<int>(data, "Geometry", "NumberOfScintillatorPlanes");
  _GEOMETRY_NumberOfSteelPlatesThin = toml::find<int>(data, "Geometry", "NumberOfSteelPlatesThin");
  _GEOMETRY_NumberOfSteelPlatesThick = toml::find<int>(data, "Geometry", "NumberOfSteelPlatesThick");
  _GEOMETRY_NumberOfSteelPlatesDouble = toml::find<int>(data, "Geometry", "NumberOfSteelPlatesDouble");
  _META_version_major = toml::find<int>(data, "Meta", "Version", "Major");
  _META_version_minor = toml::find<int>(data, "Meta", "Version", "Minor");
  _META_version_patch = toml::find<int>(data, "Meta", "Version", "Patch");
}
