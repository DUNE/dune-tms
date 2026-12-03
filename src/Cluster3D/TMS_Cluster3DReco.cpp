#include <unordered_map>
#include <unordered_set>
#include "TMS_Cluster3DReco.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <utility>

#include "TMS_Geom.h"
#include "TMS_Hit.h"
#include "TMS_SpacePointCluster.h"
#include "TMS_SpacePointTiming.h"
#include "TMS_StageTimer.h"
#include "TMS_Readout_Manager.h"

namespace TMS_Cluster3DReco {

std::vector<TMS_KalmanFollower::FitHit> BuildFitHits(const std::vector<TMS_Hit> &hits, double barPitchMM) {
  // Light transit per mm of bar, as TMS_SpacePointTiming::TransitDelayNs / TMS_DetectorSimulation.
  const double kTransitNsPerMM = TMS_Readout_Manager::GetInstance().Get_Sim_Optical_WSFLengthMultiplier() / (0.2998 / 1.5) / 1000.0;
  std::vector<TMS_KalmanFollower::FitHit> fitHits(hits.size());
  for (std::size_t i = 0; i < hits.size(); ++i) {
    const TMS_Hit &hit = hits[i];
    const TMS_Bar::BarType type = hit.GetBar().GetBarType();
    TMS_KalmanFollower::FitHit &fitHit = fitHits[i];
    fitHit.Z = hit.GetZ();
    fitHit.Coordinate = hit.GetNotZ();
    fitHit.MeasuresX = type == TMS_Bar::kYBar;
    fitHit.SigmaMM = barPitchMM / std::sqrt(12.0);
    fitHit.Time = hit.GetT();
    fitHit.Usable = !hit.GetPedSup() && (type == TMS_Bar::kXBar || type == TMS_Bar::kYBar);
    fitHit.BarCenter = hit.GetBar().GetAxisReadoutCenter();
    fitHit.BarLength = hit.GetBar().GetBarLength();
    fitHit.IsXBar = type == TMS_Bar::kXBar;
    fitHit.TransitNsPerMM = kTransitNsPerMM;
  }
  return fitHits;
}

namespace {

// Every hit a fit used: applied hits (hit-level fit) or both hits of each
// chosen point (space-point fit), plus orphans; sorted, unique.
std::vector<int> UsedHits(const TMS_KalmanFollower::FitResult &fit, const std::vector<TMS_SpacePoint> &points) {
  std::set<int> used;
  for (const TMS_KalmanFollower::FollowedNode &node : fit.Nodes) {
    if (!node.HasHit) continue;
    if (!node.Hits.empty()) {
      for (const auto &update : node.Hits)
        if (update.Applied) used.insert(update.HitIndex);
    } else {
      const TMS_SpacePoint &point = points[node.ChosenSpacePointIndex];
      if (point.GetXHitIndex() >= 0) used.insert(point.GetXHitIndex());
      if (point.GetYHitIndex() >= 0) used.insert(point.GetYHitIndex());
    }
  }
  for (const auto &orphan : fit.Orphans) used.insert(orphan.HitIndex);
  return std::vector<int>(used.begin(), used.end());
}

}  // namespace

std::vector<Track> Run(const std::vector<TMS_SpacePoint> &points,
                       const std::vector<TMS_KalmanFollower::FitHit> &hits, const Config &config,
                       const IFieldModel &field, RunInfo *info) {
  std::vector<Track> tracks;
  if (info) *info = RunInfo();
  if (points.empty()) return tracks;
  TMS_StageTimer::Clock lap;

  // DBSCAN tolerance: the geometry's bar pitch as the base, unless set.
  TMS_SpacePointDBScan::Tolerance tolerance = config.DBScanTolerance;
  if (tolerance.BaseTransverseMM <= 0.0) tolerance.BaseTransverseMM = TMS_Geom::GetInstance().GetMaxBarPitch();

  // The follower, with this slice's hits and X/Y time differences.
  TMS_KalmanFollower::Follower follower(config.Follower, field);
  if (!hits.empty()) follower.SetHits(&hits);
  std::map<std::pair<int, int>, double> xyTimeDifference;
  if (config.UseXYTime && !hits.empty()) {
    const int nHits = static_cast<int>(hits.size());
    for (const TMS_SpacePoint &point : points) {
      const int xi = point.GetXHitIndex(), yi = point.GetYHitIndex();
      if (xi < 0 || yi < 0 || xi >= nHits || yi >= nHits) continue;
      // X-bar hit: measures y (Coordinate), at its plane z; Y-bar hit likewise for x.
      double dt = 0.0;
      if (TMS_SpacePointTiming::CorrectedXYTimeDifference(point.GetX(), point.GetY(), hits[xi].Coordinate,
                                                           hits[xi].Z, hits[xi].Time, hits[yi].Coordinate,
                                                           hits[yi].Z, hits[yi].Time, dt))
        xyTimeDifference[{xi, yi}] = dt;
    }
    follower.SetXYTimeDifferenceSource([&xyTimeDifference](const TMS_SpacePoint &point, double &dt) {
      auto it = xyTimeDifference.find({point.GetXHitIndex(), point.GetYHitIndex()});
      if (it == xyTimeDifference.end()) return false;
      dt = it->second;
      return true;
    });
  }

  lap.Lap("c3d/setup");
  // DBSCAN; which objects are track-like.
  TMS_SpacePointDBScan dbscan(points, config.DBScanMinPoints, tolerance);
  const std::vector<std::vector<int>> dbscanClusters = dbscan.RunAndGetClusterIndices();

  lap.Lap("c3d/dbscan");
  // The objects to fit: DBSCAN's clusters, or with linking, each chain of
  // linked clusters merged into one object and every unlinked cluster as is.
  std::vector<std::vector<int>> clusters;
  std::vector<std::vector<int>> chains;
  if (config.UseClusterLinking) {
    chains = TMS_ClusterLinker::LinkClusters(points, dbscanClusters, config.Linker).Chains;
    std::vector<char> linked(dbscanClusters.size(), 0);
    for (const std::vector<int> &chain : chains) {
      std::vector<int> merged;
      for (int c : chain) {
        merged.insert(merged.end(), dbscanClusters[c].begin(), dbscanClusters[c].end());
        linked[c] = 1;
      }
      std::sort(merged.begin(), merged.end());
      clusters.push_back(std::move(merged));
    }
    for (std::size_t c = 0; c < dbscanClusters.size(); ++c)
      if (!linked[c]) clusters.push_back(dbscanClusters[c]);
  } else {
    clusters = dbscanClusters;
  }
  if (info) {
    info->DBScanClusters = dbscanClusters;
    info->Chains = chains;
  }
  lap.Lap("c3d/linking");
  std::vector<std::size_t> trackLike, other;
  for (std::size_t c = 0; c < clusters.size(); ++c) {
    TMS_SpacePointCluster cluster(points, clusters[c]);
    const bool isTrackLike = cluster.IsTrackLike(config.LinearityThreshold, config.MinClusterSizeForTrack);
    (isTrackLike ? trackLike : other).push_back(c);
    if (info) info->ClusterTrackLike.push_back(isTrackLike);
  }
  if (info) info->Clusters = clusters;
  // Largest first, so a big merged cluster claims its hits before any small
  // fragment beside it can.
  const auto largestFirst = [&](std::size_t a, std::size_t b) { return clusters[a].size() > clusters[b].size(); };
  std::sort(trackLike.begin(), trackLike.end(), largestFirst);
  std::sort(other.begin(), other.end(), largestFirst);

  TMS_IterativeTrackFit::Config split = config.Split;
  split.DBScanMinPoints = config.DBScanMinPoints;
  split.DBScanTolerance = tolerance;
  split.LinearityThreshold = config.LinearityThreshold;
  split.MinClusterSizeForTrack = config.MinClusterSizeForTrack;

  TMS_IterativeTrackFit::ClaimedHits claimed;

  lap.Lap("c3d/classify");
  // --- Stage 1: track-like clusters. ---
  // Hits a cluster may not take (Config::RefuseOtherTrackHits): the given per-cluster hit sets of every other cluster
  // (ProtectAll: all other clusters; otherwise only those after it in the fitting order), restricted to hits downstream
  // of this cluster's last point (minus ProtectUpstreamMarginMM) that none of this cluster's own points uses -- so an
  // upstream piece of the same muon stays reachable and points the muon shares a hit with stay in the pool.
  // Protected hits per cluster, each with the z the downstream cut is applied to: in the first pass the largest z of
  // the cluster's points using the hit (as the protection was first written), in the second pass the hit's own z.
  struct ProtectedHits { std::unordered_map<int, double> X, Y; };
  const auto guardedFor = [&](std::size_t ic, const std::vector<ProtectedHits> &protectedHits, bool protectAll) {
    TMS_IterativeTrackFit::ClaimedHits guarded = claimed;
    const std::size_t c = trackLike[ic];
    std::unordered_set<int> ownX, ownY;
    double zmax = -1e30;
    for (int idx : clusters[c]) {
      ownX.insert(points[idx].GetXHitIndex()); ownY.insert(points[idx].GetYHitIndex());
      zmax = std::max(zmax, static_cast<double>(points[idx].GetZ()));
    }
    for (std::size_t jc = protectAll ? 0 : ic + 1; jc < trackLike.size(); ++jc) {
      if (jc == ic) continue;
      for (const auto &[hx, z] : protectedHits[jc].X)
        if (!ownX.count(hx) && z > zmax - config.ProtectUpstreamMarginMM) guarded.X.insert(hx);
      for (const auto &[hy, z] : protectedHits[jc].Y)
        if (!ownY.count(hy) && z > zmax - config.ProtectUpstreamMarginMM) guarded.Y.insert(hy);
    }
    return guarded;
  };
  // One pass over the track-like clusters; returns each cluster's fitted tracks, claiming their hits as it goes.
  const auto fitTrackLike = [&](const std::vector<ProtectedHits> *protectedHits, bool protectAll) {
    std::vector<std::vector<TMS_IterativeTrackFit::Track>> perCluster(trackLike.size());
    for (std::size_t ic = 0; ic < trackLike.size(); ++ic) {
      const std::size_t c = trackLike[ic];
      if (protectedHits == nullptr) {
        perCluster[ic] = TMS_IterativeTrackFit::FitCluster(points, clusters[c], follower, split, claimed);
      } else {
        TMS_IterativeTrackFit::ClaimedHits guarded = guardedFor(ic, *protectedHits, protectAll);
        perCluster[ic] = TMS_IterativeTrackFit::FitCluster(points, clusters[c], follower, split, guarded);
        for (const TMS_IterativeTrackFit::Track &f : perCluster[ic]) TMS_IterativeTrackFit::ClaimHits(points, f.Fit, claimed);
      }
    }
    return perCluster;
  };
  std::vector<std::vector<TMS_IterativeTrackFit::Track>> stage1;
  if (!config.RefuseOtherTrackHits) {
    stage1 = fitTrackLike(nullptr, false);
  } else {
    // First pass: protect every later track-like cluster with >= ProtectClusterMinPoints points (all its points' hits).
    std::vector<ProtectedHits> clusterHits(trackLike.size());
    const auto keepMax = [](std::unordered_map<int, double> &m, int hit, double z) {
      auto it = m.find(hit);
      if (it == m.end()) m[hit] = z; else it->second = std::max(it->second, z);
    };
    for (std::size_t ic = 0; ic < trackLike.size(); ++ic) {
      if (clusters[trackLike[ic]].size() < config.ProtectClusterMinPoints) continue;
      for (int idx : clusters[trackLike[ic]]) {
        const double z = points[idx].GetZ();
        if (points[idx].GetXHitIndex() >= 0) keepMax(clusterHits[ic].X, points[idx].GetXHitIndex(), z);
        if (points[idx].GetYHitIndex() >= 0) keepMax(clusterHits[ic].Y, points[idx].GetYHitIndex(), z);
      }
    }
    stage1 = fitTrackLike(&clusterHits, false);
    if (config.RefuseSecondPass) {
      // Second pass: refit from scratch, protecting only the hits that ended up on another cluster's track in the first
      // pass. The first pass refuses hits of clusters that later do not use them (often the muon's own last plane).
      std::vector<ProtectedHits> finalHits(trackLike.size());
      for (std::size_t ic = 0; ic < trackLike.size(); ++ic) {
        TMS_IterativeTrackFit::ClaimedHits used;
        for (const TMS_IterativeTrackFit::Track &f : stage1[ic]) TMS_IterativeTrackFit::ClaimHits(points, f.Fit, used);
        for (int h : used.X) finalHits[ic].X[h] = hits[h].Z;
        for (int h : used.Y) finalHits[ic].Y[h] = hits[h].Z;
      }
      claimed = TMS_IterativeTrackFit::ClaimedHits();
      stage1 = fitTrackLike(&finalHits, true);
    }
  }
  for (std::size_t ic = 0; ic < trackLike.size(); ++ic) {
    const std::size_t c = trackLike[ic];
    for (TMS_IterativeTrackFit::Track &fitted : stage1[ic]) {
      Track track;
      track.HitIndices = UsedHits(fitted.Fit, points);
      track.Fit = std::move(fitted.Fit);
      track.ObjectIndices = std::move(fitted.ObjectIndices);
      track.Stage = 1;
      track.ClusterIndex = static_cast<int>(c);
      track.ClusterSize = clusters[c].size();
      track.Iteration = fitted.Iteration;
      track.ClusterFlagged = fitted.ClusterFlagged;
      tracks.push_back(std::move(track));
    }
  }

  lap.Lap("c3d/fit_track_like");
  // --- Stage 2: graph search inside clusters that are not track-like. ---
  if (config.UseGraphSearch) {
    const TMS_GraphTrackFinder::Finder finder(config.Graph);
    for (std::size_t c : other) {
      // The cluster's unclaimed points.
      std::vector<int> free;
      for (int idx : clusters[c])
        if (!claimed.Uses(points[idx])) free.push_back(idx);
      if (free.size() < config.MinGraphClusterSize) continue;
      std::vector<TMS_SpacePoint> subset;
      subset.reserve(free.size());
      for (int idx : free) subset.push_back(points[idx]);

      const TMS_GraphTrackFinder::Result found = finder.Find(subset);
      for (const TMS_GraphTrackFinder::Path &path : found.Paths) {  // best first
        if (path.DistinctLayers < config.MinGraphPathLayers) continue;
        std::vector<int> object;
        for (std::size_t local : path.SpacePointIndices) {
          const int idx = free[local];
          if (!claimed.Uses(points[idx])) object.push_back(idx);  // an earlier path may have taken some
        }
        if (object.size() < config.MinGraphPathLayers) continue;
        Track track;
        if (!TMS_IterativeTrackFit::FitObject(points, object, follower, claimed, nullptr, track.Fit)) continue;
        if (TMS_IterativeTrackFit::CountHits(track.Fit) < config.MinGraphTrackHits) continue;
        TMS_IterativeTrackFit::ClaimHits(points, track.Fit, claimed);
        track.HitIndices = UsedHits(track.Fit, points);
        track.ObjectIndices.assign(object.begin(), object.end());
        track.Stage = 2;
        track.ClusterIndex = static_cast<int>(c);
        track.ClusterSize = clusters[c].size();
        tracks.push_back(std::move(track));
      }
    }
  }
  lap.Lap("c3d/graph_search");
  // --- Stitching of sequential pieces (Config::StitchSequentialTracks). ---
  if (config.StitchSequentialTracks && tracks.size() > 1) {
    // A track's end state (its last accepted node, or its single-hit
    // extension's end) and start state (the backward pass's, or its first
    // accepted node), as position + slopes at a z.
    struct Ends {
      bool ok = false;
      double sz = 0, sx = 0, sy = 0, sdx = 0, sdy = 0;  // start
      double ez = 0, ex = 0, ey = 0, edx = 0, edy = 0;  // end
    };
    auto endsOf = [](const TMS_KalmanFollower::FitResult &fit) {
      Ends e;
      const TMS_KalmanFollower::FollowedNode *first = nullptr, *last = nullptr;
      for (const TMS_KalmanFollower::FollowedNode &node : fit.Nodes)
        if (node.HasHit) {
          if (!first) first = &node;
          last = &node;
        }
      if (!first) return e;
      e.ok = true;
      e.sz = first->FilteredZ != 0.0 ? first->FilteredZ : first->Z;
      e.sx = first->FilteredX; e.sy = first->FilteredY; e.sdx = first->FilteredDXDZ; e.sdy = first->FilteredDYDZ;
      if (fit.HasStartState) {
        e.sz = fit.StartZ; e.sx = fit.StartX; e.sy = fit.StartY; e.sdx = fit.StartDXDZ; e.sdy = fit.StartDYDZ;
      }
      e.ez = last->FilteredZ != 0.0 ? last->FilteredZ : last->Z;
      e.ex = last->FilteredX; e.ey = last->FilteredY; e.edx = last->FilteredDXDZ; e.edy = last->FilteredDYDZ;
      if (fit.NExtensionHits > 0) { e.ez = fit.ExtensionEndZ; e.ex = fit.ExtensionEndX; e.ey = fit.ExtensionEndY; }
      return e;
    };
    // Score of B continuing A (lower = better); false if it does not.
    auto stitchScore = [&](const Ends &a, const Ends &b, double &score) {
      if (!a.ok || !b.ok) return false;
      if (b.sz < a.ez - config.StitchMaxOverlapMM || b.sz <= a.sz || b.ez <= a.ez) return false;
      const double gap = std::max(0.0, b.sz - a.ez);
      if (gap > config.StitchMaxGapMM) return false;
      const double tolY = config.StitchMissBaseMM + config.StitchMissPerMeterMM * gap / 1000.0, tolX = 2.0 * tolY;
      const double dz = b.sz - a.ez;
      const double mx1 = (a.ex + a.edx * dz - b.sx) / tolX, my1 = (a.ey + a.edy * dz - b.sy) / tolY;
      const double mx2 = (b.sx - b.sdx * dz - a.ex) / tolX, my2 = (b.sy - b.sdy * dz - a.ey) / tolY;
      if (std::abs(mx1) > 1 || std::abs(my1) > 1 || std::abs(mx2) > 1 || std::abs(my2) > 1) return false;
      const double c = (a.edx * b.sdx + a.edy * b.sdy + 1.0) /
                       std::sqrt((a.edx * a.edx + a.edy * a.edy + 1.0) * (b.sdx * b.sdx + b.sdy * b.sdy + 1.0));
      const double angle = std::acos(std::min(1.0, std::max(-1.0, c)));
      if (angle > config.StitchMaxAngleRad) return false;
      score = mx1 * mx1 + my1 * my1 + mx2 * mx2 + my2 * my2 + (angle / config.StitchMaxAngleRad) * (angle / config.StitchMaxAngleRad);
      return true;
    };
    auto release = [&](const TMS_KalmanFollower::FitResult &fit) {
      for (const TMS_KalmanFollower::FollowedNode &node : fit.Nodes) {
        if (!node.HasHit) continue;
        const TMS_SpacePoint &p = points[node.ChosenSpacePointIndex];
        claimed.X.erase(p.GetXHitIndex());
        claimed.Y.erase(p.GetYHitIndex());
      }
      for (const auto &orphan : fit.Orphans) {
        claimed.X.erase(orphan.HitIndex);
        claimed.Y.erase(orphan.HitIndex);
      }
    };
    bool merged = true;
    std::vector<char> failed(tracks.size() * tracks.size(), 0);  // pairs already tried without success
    while (merged) {
      merged = false;
      // The best-scoring (A, B) pair not yet tried.
      int bestA = -1, bestB = -1;
      double bestScore = 1e30;
      for (std::size_t a = 0; a < tracks.size(); ++a) {
        const Ends ea = endsOf(tracks[a].Fit);
        for (std::size_t b = 0; b < tracks.size(); ++b) {
          if (a == b || failed[a * tracks.size() + b]) continue;
          double score = 0.0;
          if (stitchScore(ea, endsOf(tracks[b].Fit), score) && score < bestScore) {
            bestScore = score;
            bestA = static_cast<int>(a);
            bestB = static_cast<int>(b);
          }
        }
      }
      if (bestA < 0) break;
      Track &A = tracks[bestA];
      Track &B = tracks[bestB];
      std::vector<int> object;
      for (const Track *t : {&A, &B})
        for (const TMS_KalmanFollower::FollowedNode &node : t->Fit.Nodes)
          if (node.HasHit) object.push_back(static_cast<int>(node.ChosenSpacePointIndex));
      std::sort(object.begin(), object.end());
      object.erase(std::unique(object.begin(), object.end()), object.end());
      release(A.Fit);
      release(B.Fit);
      TMS_KalmanFollower::FitResult fit;
      const Ends eb = endsOf(B.Fit);
      bool accept = TMS_IterativeTrackFit::FitObject(points, object, follower, claimed, nullptr, fit);
      if (accept) {
        const Ends em = endsOf(fit);
        accept = em.ok && em.ez >= eb.ez - config.StitchMaxOverlapMM &&
                 TMS_IterativeTrackFit::CountHits(fit) >=
                     std::max(TMS_IterativeTrackFit::CountHits(A.Fit), TMS_IterativeTrackFit::CountHits(B.Fit));
      }
      if (accept) {
        TMS_IterativeTrackFit::ClaimHits(points, fit, claimed);
        // Provenance bookkeeping (diagnostic only): A's own hits before its
        // first merge, and every merged piece's hits (B's, and those of any
        // pieces merged into B earlier).
        if (A.NStitches == 0) A.PreStitchHits = A.HitIndices;
        for (const std::vector<int> *piece : {&B.HitIndices, &B.PreStitchHits, &B.StitchedPieceHits})
          A.StitchedPieceHits.insert(A.StitchedPieceHits.end(), piece->begin(), piece->end());
        std::sort(A.StitchedPieceHits.begin(), A.StitchedPieceHits.end());
        A.StitchedPieceHits.erase(std::unique(A.StitchedPieceHits.begin(), A.StitchedPieceHits.end()),
                                  A.StitchedPieceHits.end());
        A.NStitches += 1 + B.NStitches;
        A.HitIndices = UsedHits(fit, points);
        A.Fit = std::move(fit);
        tracks.erase(tracks.begin() + bestB);
        failed.assign(tracks.size() * tracks.size(), 0);
        merged = true;
      } else {
        TMS_IterativeTrackFit::ClaimHits(points, A.Fit, claimed);
        TMS_IterativeTrackFit::ClaimHits(points, B.Fit, claimed);
        failed[bestA * tracks.size() + bestB] = 1;
        merged = true;  // try the next-best pair
      }
    }
  }

  lap.Lap("c3d/stitching");
  // --- Shadow-track absorption (Config::AbsorbShadowTracks). ---
  if (config.AbsorbShadowTracks && !hits.empty() && tracks.size() > 1) {
    // A track's coordinate at z in one view: its fitted node nearest in z,
    // carried straight to z.
    auto coordinateAt = [](const TMS_KalmanFollower::FitResult &fit, double z, bool measuresX, double &out) {
      const TMS_KalmanFollower::FollowedNode *nearest = nullptr;
      double best = 0.0;
      for (const TMS_KalmanFollower::FollowedNode &node : fit.Nodes) {
        if (!node.HasHit) continue;
        const double nz = node.FilteredZ != 0.0 ? node.FilteredZ : node.Z;
        if (!nearest || std::abs(nz - z) < best) {
          nearest = &node;
          best = std::abs(nz - z);
        }
      }
      if (!nearest) return false;
      const double nz = nearest->FilteredZ != 0.0 ? nearest->FilteredZ : nearest->Z;
      out = measuresX ? nearest->FilteredX + nearest->FilteredDXDZ * (z - nz)
                      : nearest->FilteredY + nearest->FilteredDYDZ * (z - nz);
      return true;
    };
    auto zRange = [&](const Track &t, double &lo, double &hi) {
      lo = 1e30;
      hi = -1e30;
      for (int h : t.HitIndices) {
        lo = std::min(lo, hits[h].Z);
        hi = std::max(hi, hits[h].Z);
      }
    };
    std::vector<std::size_t> order(tracks.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    // Biggest first: a track can only be absorbed into a bigger one.
    std::sort(order.begin(), order.end(),
              [&](std::size_t a, std::size_t b) { return tracks[a].HitIndices.size() > tracks[b].HitIndices.size(); });
    std::vector<char> removed(tracks.size(), 0);
    for (std::size_t bi = order.size(); bi-- > 1;) {
      Track &b = tracks[order[bi]];
      if (b.HitIndices.empty()) continue;
      double b0, b1;
      zRange(b, b0, b1);
      for (std::size_t ai = 0; ai < bi; ++ai) {
        if (removed[order[ai]]) continue;
        Track &a = tracks[order[ai]];
        double a0, a1;
        zRange(a, a0, a1);
        if (std::min(a1, b1) - std::max(a0, b0) <= 0.0) continue;  // no z overlap
        std::vector<int> onA;
        for (int h : b.HitIndices) {
          const TMS_KalmanFollower::FitHit &hit = hits[h];
          double c = 0.0;
          if (!coordinateAt(a.Fit, hit.Z, hit.MeasuresX, c)) continue;
          const double pitch = hit.SigmaMM * std::sqrt(12.0);
          if (std::abs(hit.Coordinate - c) <= config.ShadowTolerancePitch * pitch) onA.push_back(h);
        }
        if (onA.size() < config.ShadowHitFraction * b.HitIndices.size()) continue;
        // B is A's shadow: A takes B's on-A hits; B goes.
        for (int h : onA)
          if (!std::binary_search(a.HitIndices.begin(), a.HitIndices.end(), h)) a.ShadowHits.push_back(h);
        a.HitIndices.insert(a.HitIndices.end(), onA.begin(), onA.end());
        std::sort(a.HitIndices.begin(), a.HitIndices.end());
        a.HitIndices.erase(std::unique(a.HitIndices.begin(), a.HitIndices.end()), a.HitIndices.end());
        removed[order[bi]] = 1;
        break;
      }
    }
    std::vector<Track> kept;
    kept.reserve(tracks.size());
    for (std::size_t i = 0; i < tracks.size(); ++i)
      if (!removed[i]) kept.push_back(std::move(tracks[i]));
    tracks.swap(kept);
  }
  lap.Lap("c3d/shadow_absorption");
  for (Track &track : tracks) FillHitProvenance(track, points);
  return tracks;
}

void FillHitProvenance(Track &track, const std::vector<TMS_SpacePoint> &points) {
  const TMS_KalmanFollower::FitResult &fit = track.Fit;
  // How the final fit holds each hit. A hit both applied and recorded as an
  // orphan cannot happen (extension and pickup skip applied hits), but the
  // walk takes precedence if it ever did.
  std::map<int, int> stage;
  std::map<int, std::pair<double, double>> resid;
  for (const TMS_KalmanFollower::FitResult::OrphanHit &orphan : fit.Orphans)
  {
    stage[orphan.HitIndex] = orphan.FromUpstream ? kHitStageUpstream : orphan.FromExtension ? kHitStageExtension : kHitStageOrphan;
    resid[orphan.HitIndex] = {orphan.Residual, orphan.ResidualVar};
  }
  for (const TMS_KalmanFollower::FollowedNode &node : fit.Nodes) {
    if (!node.HasHit) continue;
    if (!node.Hits.empty()) {
      for (const auto &update : node.Hits)
        if (update.Applied) { stage[update.HitIndex] = kHitStageWalk; resid[update.HitIndex] = {update.Residual, update.ResidualVar}; }
    } else {
      const TMS_SpacePoint &point = points[node.ChosenSpacePointIndex];
      if (point.GetXHitIndex() >= 0) stage[point.GetXHitIndex()] = kHitStageWalk;
      if (point.GetYHitIndex() >= 0) stage[point.GetYHitIndex()] = kHitStageWalk;
    }
  }
  const auto contains = [](const std::vector<int> &sorted, int h) {
    return std::binary_search(sorted.begin(), sorted.end(), h);
  };
  std::vector<int> preReseed = fit.HitsBeforeReseed, preStitch = track.PreStitchHits;
  std::sort(preReseed.begin(), preReseed.end());
  std::sort(preStitch.begin(), preStitch.end());

  track.HitStage.assign(track.HitIndices.size(), kHitStageUnknown);
  track.HitOrigin.assign(track.HitIndices.size(), 0);
  track.HitResidual.assign(track.HitIndices.size(), 0.f);
  track.HitResidualVar.assign(track.HitIndices.size(), -1.f);
  for (std::size_t i = 0; i < track.HitIndices.size(); ++i) {
    const int h = track.HitIndices[i];
    const auto found = stage.find(h);
    const bool inFit = found != stage.end();
    track.HitStage[i] = inFit ? found->second : kHitStageShadow;
    { const auto rv = resid.find(h); if (rv != resid.end()) { track.HitResidual[i] = rv->second.first; track.HitResidualVar[i] = rv->second.second; } }
    if (!inFit) continue;  // shadow hits never went through the fit
    int origin = 0;
    if (fit.NReseedPassesKept > 0 && !contains(preReseed, h)) origin |= kHitOriginReseed;
    if (track.NStitches > 0 && !contains(preStitch, h)) {
      origin |= contains(track.StitchedPieceHits, h) ? kHitOriginStitchPiece : kHitOriginStitchRefit;
    }
    track.HitOrigin[i] = origin;
  }
}

}  // namespace TMS_Cluster3DReco
