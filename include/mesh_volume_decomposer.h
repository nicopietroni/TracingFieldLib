/*
 * //Non-Commercial License Agreement
 * //Copyright (c) 2025, Nico Pietroni
 * //
 * //1. Permission is hereby granted to use, copy, modify, and distribute
 * //   this software for academic research, teaching, and personal
 * //   non-commercial purposes, provided that this copyright notice is
 * //   included in all copies or substantial portions of the software.
 * //
 * //2. Commercial use of this software, including but not limited to use in
 * //   commercial products, services, tools, or consulting, is strictly
 * //   prohibited without prior written permission from the copyright holder.
 * //
 * //3. This software is provided "as is", without warranty of any kind,
 * //   express or implied, including but not limited to the warranties of
 * //   merchantability, fitness for a particular purpose, and
 * //   noninfringement. In no event shall the authors or copyright holders
 * //   be liable for any claim, damages, or other liability, arising from,
 * //   out of, or in connection with the software or the use or other
 * //   dealings in the software.
 * //
 * //4. For commercial licensing, please contact:
 * //   Nico Pietroni
 * //   Email: nico.pietroni@gmail.com
 */

#ifndef MESH_VOLUME_DECOMPOSER_H
#define MESH_VOLUME_DECOMPOSER_H

// THE INIT PIPELINE of the volume decomposer: remesh of the input surface,
// tet mesh (TetGen with the concave strips), topological refinement, frame
// field with its refinements, M3 graph, check + repair of its connectivity.
// Static functions on the data of the main (Data: references to its
// variables) with the parameters of the GUI (InitParam); the drawing is not
// here (the main updates it after each step).

#include "field_graph/initialize_frame_graph_M3.h"
#include "frame_field_refine.h"
#include "sh_frame_field.h"
#include "tetra_smooth.h"
#include <IO/io_obj.h>
#include <IO/io_poly.h>
#include "tetra_refine.h"
#include "foil_untangle.h"
#include <field_graph/graph_frame_field_sheet_iterative_optimizer_M3.h>
#include "foil_pieces.h"
#include "foil_tet_deform.h"
#include "surface_thickness.h"
#include "arap.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <fstream>
#include <functional>
#include <field_graph/graph_frame_connectivity_M3.h>
#include <field_graph/label_graph_functions.h>
#include <field_graph/m3_graph_non_manifold_refiner.h>
#include <field_graph/prepare_m3_graph_for_tracing.h>
#include <frame_field.h>
#include <frame_field_functions.h>
#include <frame_field_singularities.h>
#include <iostream>
#include <sstream>
#include <string>
#include <cstdio>
#include <fcntl.h>
#include <unistd.h>
#include <map>
#include <memory>
#include <mesh_features.h>
#include <pos4.h>
#include <set>
#include <smooth_frame_field.h>
#include <string>
#include <surface_tetrahedralizer.h>
#include <triangular_remesh.h>
#include <vector>

// (the parameters of the remesher by an alias in Geo: found whether
// TriRemParam is in Geo or global)
namespace Geo {
template <class S> using SurfRemeshParam = TriRemParam<S>;
}

template <class ScalarType> class MeshVolumeDecomposer {
public:
  typedef Geo::Point3<ScalarType> CoordType;
  typedef Field::FrameField<ScalarType> FrameType;
  typedef std::pair<int, int> EdgeType;

  // repair of the connectivity: by activating links or by refinement
  enum RepairModeType { RepairByLinks = 0, RepairByRefine = 1 };

  // PARAMETERS (copied from the GUI before each step)
  struct InitParam {
    // features by angle (degrees)
    ScalarType FeatureAngle = 45;
    // the features cleaned (MeshFeatures::FeatureCornersClean): the dangling
    // ends eroded by FeatureErode edges and grown back by FeatureDilate
    // (spurs and short open pieces shorter than that removed; the closed
    // networks untouched)
    int FeatureErode = 2;
    // the faces through a CORNER of the input mesh (D.Corners) disabled in
    // the graph: no foil through a corner (the concave nodes kept)
    bool DisableMeshCorners = true;
    // the sequence: at most TWO foils through a vertex (a corner formed by
    // two traced foils: the faces through it off for the next ones)
    bool CornerTwoFoils = true;
    int FeatureDilate = 2;
    // REMESH: target edge length in % of the bounding box diagonal; the
    // remeshed surface saved next to SurfacePath (_remesh.obj)
    ScalarType RemeshSizePerc = 6;
    // ADAPTIVE TO THE THIN WALLS: the size map of the remesh from the
    // thickness of the surface (ThicknessSizeMap): at least ThicknessLayers
    // elements across each wall, at most the remesh size, graded
    // (ThicknessGrading: growth per unit of distance). TetGen follows the
    // surface (it grades the tetras from the boundary)
    // bool AdaptiveThickness = false;
    bool AdaptiveThickness = true;
    // TRACING: the SAT solution minimized by greedy local moves (no ILP:
    // SheetIterativeOptimizerM3); AlignWeight as the base cost of the ILP
    // bool GreedyMinimize = false;
    // (now one of the solvers, Solver)
    // TRACING: the solver of the traces (SolveWithMode): the SAT only, the
    // SAT then the greedy moves, the ILP from the SAT, the ILP from the
    // greedy moves on the SAT, the ILP from scratch
    enum SolverType {
      SolverSAT = 0,
      SolverSATGreedy = 1,
      SolverSATILP = 2,
      SolverSATGreedyILP = 3,
      SolverILP = 4
    };
    int Solver = SolverSATILP;
    // TRACING: all the messages of the solvers (SAT, greedy, ILP, Gurobi,
    // kissat); false: only the times of each phase and the sets traced
    // (QuietOutput, Report)
    bool Verbose = false;
    // TRACING: with the M3 switches the ILP from scratch (no SAT start, no
    // band): a SAT solution with switches can be far from the good one and
    // the ILP in a band around it cannot change its topology
    bool SwitchesILPFromScratch = true;
    // with the M3 switches, before the ILP from scratch: the SAT as a quick
    // check (UNSAT: not solved at once, no ILP proving it). Sensible with
    // the precomputed switch paths (the switch arcs only on them: the SAT
    // cannot wander)
    bool SwitchesSATCheck = false;
    // ScalarType GreedyAlignWeight = 100;
    // (the weight of the alignment as in the ILP: 1000 for the worst face)
    ScalarType GreedyAlignWeight = 1000;
    int ThicknessLayers = 2;
    // ScalarType ThicknessGrading = 0.5;
    // (0.5: from s to 2s in about two elements, a visible jump)
    ScalarType ThicknessGrading = 0.2;
    // smoothing steps of the size map (never coarser than the thickness asks)
    int ThicknessSmooth = 5;
    std::string SurfacePath;
    // TETGEN: the tet mesh saved next to the surface (.mesh)
    bool SaveTetMesh = false;
    // TOPOLOGICAL REFINE (after TetGen and after the field): internal edges
    // between surface vertices, tetras with two surface faces; not at the
    // concave feature vertices
    bool TopologicalRefine = true;
    bool TopoSkipConcave = true;
    // with the topological refine: the SURFACE edges between two feature
    // vertices that are not feature edges (e.g. across a face between two
    // feature lines) are split too: otherwise no sheet can pass between the
    // two features there (the midpoint is on the surface, the geometry of
    // the surface does not change)
    bool TopoSplitBetweenFeatures = true;
    // FIELD (SPH or iterative) with the custom refine (the refiner computes
    // the field): between the singular lines too close, on the paths, on
    // the U turns
    bool CustomRefine = false;
    int RefineMinGap = 2;
    int RefineMaxRounds = 5;
    bool RefineOnlyPaths = false;
    bool RefineDetectFolds = true;
    bool RefineRecomputeField = false;
    // laplacian smoothing of the vertices added by a refinement
    bool RefineSmoothNew = true;
    // rings of tetras around the singular lines (Refine Around Sing)
    int RefineSingRings = 0;
    // after the field: the planes of the two sheets of each concave edge
    // (only for a tet mesh not made from a surface), before them the
    // refinement around the singular lines near the concave features
    bool RefineConcaveAfterFrame = true;
    bool RefineSingNearConcave = true;
    int ConcaveSingDist = 2;
    // GRAPH
    bool DeactivateTangent = true;
    bool DeactivateEmptyLabel = true;
    bool DeactivateDeadEnds = true;
    bool DisableOpp = true;
    bool ChainSingularEdges = true;
    bool ChainAllEdges = true;
    ScalarType IncreaseWThr = 1;
    // switch arcs (M3 direction changes): from the singular vertices, only
    // along the walks
    bool DeviationArcs = true;
    bool SwitchFromSing = true;
    bool SwitchSideEdges = true;
    // the walks of the switch candidates also from the vertices of the
    // concave features (a foil leaving a concave feature switches along
    // the walks from it, e.g. a tube around a concave ring)
    // bool SwitchFromConcave = true;
    // (off: back as with 150 s)
    bool SwitchFromConcave = false;
    // PRECOMPUTED SWITCH PATHS (M6): the switch arcs only on switch lines
    // precomputed from the concave chains (the walk of the sheet leaving
    // the chain, to the surface or a singularity), each taken whole or not
    // at all by the ILP; at least SwitchPathMin per chain, one every
    // SwitchPathStep average edge lengths
    // bool SwitchPaths = false;
    // (on by default)
    bool SwitchPaths = true;
    int SwitchPathMin = 8;
    ScalarType SwitchPathStep = 4;
    // TRACING a set (sequence): only the switch arcs on the walks from its
    // own concave chains (and from the singular vertices), the others off
    // for its trace (RestrictSwitchesToSet)
    // bool SwitchesOwnSet = true;
    // (off: back as with 150 s)
    bool SwitchesOwnSet = false;
    // strips of faces between consecutive concave nodes forced connected;
    // everything enabled near the concave features before the check
    bool ConnectConcaveStrips = true;
    bool ConcaveZoneAll = true;
    // REPAIR
    int RepairMode = RepairByLinks;
    int NMRefineRounds = 3;
    // BATCH INIT: the steps
    bool BatchRemesh = true;
    bool BatchTetGen = true;
    bool BatchField = true;
    bool BatchGraph = true;
    bool BatchRepair = true;
  };

  // DATA: references to the variables of the main
  struct Data {
    // input surface (after the cleaning: the remesh starts from it)
    std::vector<CoordType> &OrigSurfVertPos;
    std::vector<std::vector<int>> &OrigSurfExtFace;
    // current surface (input or boundary of the tet mesh)
    std::vector<CoordType> &SurfVertPos;
    std::vector<std::vector<int>> &SurfExtFace;
    std::vector<CoordType> &SurfFaceNormals;
    std::vector<CoordType> &SurfVertNormals;
    std::vector<std::vector<int>> &NextF;
    std::vector<std::vector<int>> &NextE;
    // features of the surface
    std::vector<EdgeType> &Features;
    std::vector<EdgeType> &ConvexFeatures;
    std::vector<EdgeType> &ConcaveFeatures;
    std::vector<int> &Corners;
    // tet mesh
    std::vector<CoordType> &VertPos;
    std::vector<std::vector<int>> &PolyConnectivity;
    std::vector<std::vector<int>> &NextPoly;
    std::vector<std::vector<int>> &NextPolyF;
    std::vector<int> &ExtPoly;
    std::vector<int> &ExtPolyFaceIndex;
    Geo::Box3<ScalarType> &MeshBox;
    // TetGen with the concave strips; the strips kept (positions) for the
    // smoothing of the refinements
    Geo::SurfaceTetrahedralizer<ScalarType> &SurfTet;
    std::vector<std::array<CoordType, 3>> &ConcaveStripTris;
    // only the surface (no tet mesh yet); tet mesh made from a surface
    bool &SurfaceOnly;
    bool &MeshFromSurface;
    // field and its singularities
    std::vector<FrameType> &TetraFrameField;
    std::vector<FrameType> &VertFrameField;
    std::vector<Pos4> &FrameSingPos;
    std::vector<int> &FrameSingValue;
    // graph
    std::vector<std::vector<int>> &TetraInternalFaces;
    std::vector<std::vector<int>> &FT;
    std::vector<std::vector<int>> &FTIndex;
    std::vector<FrameType> &InternalFacesFrameField;
    Geo::LabelNeighOrientedGraph<ScalarType> &Graph;
    LabelGraph_ConnectivityM3<ScalarType> &Connectivity;
    PrepareM3GraphForTracing<ScalarType> &GraphPrep;
    M3GraphNonManifoldRefiner<ScalarType> &NMRefiner;
    // the surface and singular vertices (end of the switch lines), the
    // singular vertices
    std::vector<int> &SwitchEndVerts;
    std::set<int> &SingularVerts;
    // results of the check / repair
    std::vector<EdgeType> &NonManifoldNodev;
    std::vector<int> &ConcaveBadJoint;
    std::set<int> &ConcaveImpossibleVerts;
    // status
    bool &HasFrameField;
    bool &HasGraph;
    bool &HasCheckedGraph;
  };

  // what a batch did
  struct BatchResult {
    bool Remeshed = false;
    bool Tetrahedralized = false;
    bool FieldComputed = false;
    bool GraphBuilt = false;
    bool Repaired = false;
    // stopped before the end (a needed step failed or not possible)
    bool Stopped = false;
  };

  // ------------------------------------------------------------------------
  // SURFACE AND FEATURES
  // ------------------------------------------------------------------------

  // the boundary of the tet mesh as the surface (normals, adjacency)
  static void UpdateExternalMesh(Data &D) {
    Tetra::GetPPAdjacency(D.PolyConnectivity, D.NextPoly, D.NextPolyF);
    // extract only external surface
    Tetra::FFExternalMesh(D.PolyConnectivity, D.NextPoly, D.NextPolyF,
                          D.SurfExtFace, D.ExtPoly, D.ExtPolyFaceIndex);
    D.SurfVertPos = D.VertPos;
    RemoveUnfererencedVert<ScalarType>(D.SurfVertPos, D.SurfExtFace);
    ComputeNormals(D.SurfVertPos, D.SurfExtFace, D.SurfFaceNormals,
                   D.SurfVertNormals);
    Geo::getFFAdjacency(D.SurfExtFace, D.NextF, D.NextE);
  }

  // THE FEATURES OF THE SURFACE by the angle, cleaned (the library's
  // FeatureCornersClean: single face features off, dangling ends eroded and
  // dilated, the corners again)
  static void ComputeFeatures(Data &D, const InitParam &P) {
    Geo::MeshFeatures<ScalarType>::FeatureCornersClean(
        D.SurfVertPos, D.SurfExtFace, P.FeatureAngle, D.Features, D.Corners,
        P.FeatureErode, P.FeatureDilate);
  }

  // convex / concave features from the features
  static void UpdateFeaturesType(Data &D) {
    std::vector<Geo::FeatureType> FeaturesType;
    Geo::MeshFeatures<ScalarType>::getFeatureTypes(
        D.SurfVertPos, D.SurfExtFace, D.Features, FeaturesType);
    D.ConvexFeatures.clear();
    D.ConcaveFeatures.clear();
    for (size_t i = 0; i < FeaturesType.size(); i++) {
      if (FeaturesType[i] == Geo::FTConcave)
        D.ConcaveFeatures.push_back(D.Features[i]);
      if (FeaturesType[i] == Geo::FTConvex)
        D.ConvexFeatures.push_back(D.Features[i]);
    }
  }

  // the features of the new surface from the ones of the old surface, by
  // position (TetraRefine::RemapFeaturesByPosition: the same feature lines,
  // split where the surface was refined); by the angle if there were none
  static void UpdateFeaturesFrom(Data &D, const InitParam &P,
                                 const std::vector<CoordType> &OldPos,
                                 const std::vector<EdgeType> &OldFeatures,
                                 const std::vector<int> &OldCorners) {
    if (OldFeatures.empty()) {
      // Geo::MeshFeatures<ScalarType>::FeatureCorners(
      //     D.SurfVertPos, D.SurfExtFace, P.FeatureAngle, D.Features,
      //     D.Corners);
      ComputeFeatures(D, P);
      return;
    }
    TetraRefine::RemapFeaturesByPosition<ScalarType>(
        OldPos, OldFeatures, OldCorners, D.SurfVertPos, D.SurfExtFace,
        D.Features, D.Corners);
    std::cout << "Features kept by position: " << OldFeatures.size() << " -> "
              << D.Features.size() << " edges, " << D.Corners.size()
              << " corners" << std::endl;
  }

  // the feature edges as vertex pairs of the tet mesh
  static void MapFeaturesOnTetraM(const Data &D,
                                  std::vector<EdgeType> &FeatureTetraM) {
    MapEdgesOnTetraM(D, D.Features, FeatureTetraM, true);
  }

  // the concave feature edges as vertex pairs of the tet mesh
  static void MapConcaveFeaturesOnTetraM(const Data &D,
                                         std::vector<EdgeType> &ConcaveTetraM) {
    MapEdgesOnTetraM(D, D.ConcaveFeatures, ConcaveTetraM, false);
  }

  // ------------------------------------------------------------------------
  // REMESH AND TET MESH
  // ------------------------------------------------------------------------

  // REMESH of the input surface (Geo::TriRemesh): target edge length
  // RemeshSizePerc % of the bounding box diagonal, the features and corners
  // kept; then the pipeline starts again from the new surface (only the
  // surface). Saved next to the input (_remesh.obj, features as "l").
  // Returns false if it failed
  // SIZE MAP FROM THE THICKNESS (SurfaceThickness) of the surface that the
  // remesh starts from (the loaded one): one size per its vertex
  static void ThicknessSizeMap(const Data &D, const InitParam &P,
                               std::vector<ScalarType> &Size) {
    const std::vector<CoordType> &V =
        D.OrigSurfVertPos.empty() ? D.SurfVertPos : D.OrigSurfVertPos;
    const std::vector<std::vector<int>> &F =
        D.OrigSurfExtFace.empty() ? D.SurfExtFace : D.OrigSurfExtFace;
    Geo::Box3<ScalarType> B;
    B.Init(V);
    std::vector<ScalarType> Thick;
    Geo::SurfaceThickness<ScalarType>::VertThickness(V, F, Thick);
    Geo::SurfaceThickness<ScalarType>::SizeFromThickness(
        V, F, Thick, B.Diag() * P.RemeshSizePerc / (ScalarType)100,
        P.ThicknessLayers, P.ThicknessGrading, Size, P.ThicknessSmooth);
  }

  // SizeMap (optional, any density map from outside): the wanted edge length
  // at each vertex of the surface the remesh starts from (the loaded one);
  // the remesh is adaptive with it, the remesh size the largest. Without
  // it and with AdaptiveThickness: the map of the thickness
  static bool RemeshSurface(Data &D, const InitParam &P,
                            const std::vector<ScalarType> *SizeMap = nullptr) {
    // always from the loaded surface (not from the last remesh), with its
    // features by the current feature angle
    if (!D.OrigSurfVertPos.empty() && !D.OrigSurfExtFace.empty()) {
      D.SurfVertPos = D.OrigSurfVertPos;
      D.SurfExtFace = D.OrigSurfExtFace;
      // Geo::MeshFeatures<ScalarType>::FeatureCorners(
      //     D.SurfVertPos, D.SurfExtFace, P.FeatureAngle, D.Features,
      //     D.Corners);
      ComputeFeatures(D, P);
    }
    if (D.SurfVertPos.empty() || D.SurfExtFace.empty())
      return false;
    Geo::SurfRemeshParam<ScalarType> RemP;
    D.MeshBox.Init(D.SurfVertPos);
    RemP.TargetL = D.MeshBox.Diag() * P.RemeshSizePerc / (ScalarType)100;
    // the feature edges and the corners (vertex pairs / vertices)
    std::set<EdgeType> FeatE;
    for (auto &E : D.Features)
      FeatE.insert(SortedE(E.first, E.second));
    RemP.IsFaceEFeature.assign(D.SurfExtFace.size(),
                               std::vector<bool>(3, false));
    for (size_t f = 0; f < D.SurfExtFace.size(); f++)
      for (int j = 0; j < 3; j++) {
        int a = D.SurfExtFace[f][j], b = D.SurfExtFace[f][(j + 1) % 3];
        if (FeatE.count(SortedE(a, b)) > 0)
          RemP.IsFaceEFeature[f][j] = true;
      }
    RemP.IsVertCorner.assign(D.SurfVertPos.size(), false);
    for (int c : D.Corners)
      if ((c >= 0) && (c < (int)D.SurfVertPos.size()))
        RemP.IsVertCorner[c] = true;
    // ADAPTIVE: the size map from outside, or the one of the thickness;
    // the remesh size the largest
    std::vector<ScalarType> Map;
    if ((SizeMap != nullptr) && (SizeMap->size() == D.SurfVertPos.size()))
      Map = *SizeMap;
    else if (P.AdaptiveThickness)
      ThicknessSizeMap(D, P, Map);
    if (Map.size() == D.SurfVertPos.size()) {
      RemP.VertSize.resize(Map.size());
      for (size_t i = 0; i < Map.size(); i++)
        RemP.VertSize[i] = std::min(RemP.TargetL, Map[i]);
      RemP.adaptive = true;
    }
    std::cout << "REMESHING the surface, edge length " << RemP.TargetL
              << (RemP.adaptive ? " (at most, adaptive)" : "")
              << std::endl;
    int Steps = Geo::TriRemesh<ScalarType>(D.SurfVertPos, D.SurfExtFace, RemP);
    if (Steps < 0) {
      std::cout << "Remesh failed (manifoldness broken)" << std::endl;
      return false;
    }
    std::cout << "Remeshed: " << D.SurfVertPos.size() << " vertices, "
              << D.SurfExtFace.size() << " triangles" << std::endl;
    // the pipeline from the start (as after loading the surface)
    D.VertPos.clear();
    D.PolyConnectivity.clear();
    ComputeNormals(D.SurfVertPos, D.SurfExtFace, D.SurfFaceNormals,
                   D.SurfVertNormals);
    Geo::getFFAdjacency(D.SurfExtFace, D.NextF, D.NextE);
    D.MeshBox.Init(D.SurfVertPos);
    D.SurfaceOnly = true;
    D.MeshFromSurface = false;
    D.ConcaveStripTris.clear();
    D.SurfTet.Clear();
    ResetField(D);
    // the features and corners kept by the remesher (its arrays are
    // updated with the mesh): only the ones of the input surface (before:
    // with the ones by the feature angle on the new surface, which added
    // sharp edges made by the remesh); by the feature angle only if the
    // arrays are not consistent
    D.Features.clear();
    D.Corners.clear();
    if ((RemP.IsFaceEFeature.size() == D.SurfExtFace.size()) &&
        (RemP.IsVertCorner.size() == D.SurfVertPos.size())) {
      std::set<EdgeType> FE;
      for (size_t f = 0; f < D.SurfExtFace.size(); f++)
        for (int j = 0; j < 3; j++)
          if (RemP.IsFaceEFeature[f][j])
            FE.insert(SortedE(D.SurfExtFace[f][j],
                              D.SurfExtFace[f][(j + 1) % 3]));
      // std::vector<EdgeType> AngleF;
      // std::vector<int> AngleC;
      // Geo::MeshFeatures<ScalarType>::FeatureCorners(
      //     D.SurfVertPos, D.SurfExtFace, P.FeatureAngle, AngleF, AngleC);
      // for (auto &E : AngleF)
      //   FE.insert(SortedE(E.first, E.second));
      D.Features.assign(FE.begin(), FE.end());
      std::set<int> CS;
      for (size_t v = 0; v < D.SurfVertPos.size(); v++)
        if (RemP.IsVertCorner[v])
          CS.insert((int)v);
      D.Corners.assign(CS.begin(), CS.end());
      std::cout << "Features after the remesh (the ones of the input, kept "
                   "by the remesher): "
                << D.Features.size() << " edges, " << D.Corners.size()
                << " corners" << std::endl;
    } else
      // Geo::MeshFeatures<ScalarType>::FeatureCorners(
      //     D.SurfVertPos, D.SurfExtFace, P.FeatureAngle, D.Features,
      //     D.Corners);
      ComputeFeatures(D, P);
    UpdateFeaturesType(D);
    // the remeshed surface saved, with the feature edges as "l" elements
    if (!P.SurfacePath.empty()) {
      std::vector<std::vector<ScalarType>> OutPos(D.SurfVertPos.size());
      for (size_t v = 0; v < D.SurfVertPos.size(); v++)
        OutPos[v] = {D.SurfVertPos[v].X, D.SurfVertPos[v].Y,
                     D.SurfVertPos[v].Z};
      std::vector<std::vector<int>> OutElem = D.SurfExtFace;
      for (auto &E : D.Features)
        OutElem.push_back({E.first, E.second});
      std::string OutPath = RemoveExtension(P.SurfacePath) + "_remesh.obj";
      if (WriteOBJ<ScalarType>(OutPath, OutPos, OutElem))
        std::cout << "Saved " << OutPath << " (" << D.Features.size()
                  << " feature edges as l)" << std::endl;
      else
        std::cout << "Could not save " << OutPath << std::endl;
    }
    return true;
  }

  // TOPOLOGICAL REFINEMENT: only internal edges split at their midpoint,
  // the surface does not change (the internal edges between two surface
  // vertices, the tetras with two surface faces), not at the concave
  // feature vertices (TopoSkipConcave). TetOrigin / Tracked: see
  // TetraRefine::SplitMarkedEdges. Returns the number of split edges
  // (before: one pass only; a feature edge split between two corners makes
  // a new feature vertex, the surface edges from it to another feature
  // vertex were not seen)
  // static int TopologicalRefineTets(Data &D, const InitParam &P,
  //                                  std::vector<int> *TetOrigin = nullptr,
  //                                  std::vector<EdgeType> *Tracked = nullptr) {
  //   if (!P.TopologicalRefine)
  //     return 0;
  //   std::set<TetraRefine::EdgeKey> Marked;
  //   // the concave feature vertices (tet mesh indices) not touched
  //   std::set<int> SkipV;
  //   if (P.TopoSkipConcave) {
  //     std::vector<EdgeType> ConcaveTetraM;
  //     MapConcaveFeaturesOnTetraM(D, ConcaveTetraM);
  //     for (auto &E : ConcaveTetraM) {
  //       SkipV.insert(E.first);
  //       SkipV.insert(E.second);
  //     }
  //   }
  //   int NumE = TetraRefine::MarkInternalEdgesBetweenSurfaceVerts(
  //       D.PolyConnectivity, Marked, SkipV.empty() ? nullptr : &SkipV);
  //   int NumT = TetraRefine::MarkTetraWithTwoSurfaceFaces(
  //       D.PolyConnectivity, Marked, SkipV.empty() ? nullptr : &SkipV);
  //   // the surface edges between two feature vertices (not feature edges)
  //   // and the feature edges between two corners (TetraRefine)
  //   int NumF = 0, NumFC = 0;
  //   if (P.TopoSplitBetweenFeatures && !D.Features.empty()) {
  //     std::vector<EdgeType> FeatTetraM;
  //     MapEdgesOnTetraM(D, D.Features, FeatTetraM, false);
  //     std::set<int> CornerV;
  //     {
  //       std::vector<EdgeType> CE;
  //       for (int c : D.Corners)
  //         if ((c >= 0) && (c < (int)D.SurfVertPos.size()))
  //           CE.push_back(EdgeType(c, c));
  //       std::vector<EdgeType> CT;
  //       MapEdgesOnTetraM(D, CE, CT, false);
  //       for (auto &E : CT)
  //         CornerV.insert(E.first);
  //     }
  //     const std::set<int> *Skip = SkipV.empty() ? nullptr : &SkipV;
  //     NumF = TetraRefine::MarkSurfaceEdgesBetweenFeatureVerts(
  //         D.PolyConnectivity, FeatTetraM, Marked, Skip);
  //     NumFC = TetraRefine::MarkFeatureEdgesBetweenCorners(FeatTetraM, CornerV,
  //                                                         Marked, Skip);
  //   }
  //   if (Marked.empty())
  //     return 0;
  //   int NumSplit = TetraRefine::SplitMarkedEdges<ScalarType>(
  //       D.VertPos, D.PolyConnectivity, Marked, Tracked, TetOrigin);
  //   std::cout << "Topological refinement: " << NumE
  //             << " internal edges between surface vertices, " << NumT
  //             << " tetras with two surface faces, " << NumF
  //             << " surface edges between feature vertices, " << NumFC
  //             << " feature edges between two corners, " << NumSplit
  //             << " edges split" << std::endl;
  //   return NumSplit;
  // }

  // REPEATED until nothing is marked (at most MaxPasses): the splits of a
  // pass can make new edges to split (the midpoint of a feature edge split
  // between two corners is a new feature vertex). TetOrigin / Tracked: as
  // in one pass, composed along the passes
  static int TopologicalRefineTets(Data &D, const InitParam &P,
                                   std::vector<int> *TetOrigin = nullptr,
                                   std::vector<EdgeType> *Tracked = nullptr) {
    if (!P.TopologicalRefine)
      return 0;
    const int MaxPasses = 4;
    int Total = 0;
    std::vector<int> Origin; // tet of the input of each tet now
    if (TetOrigin != nullptr) {
      Origin.resize(D.PolyConnectivity.size());
      for (size_t t = 0; t < Origin.size(); t++)
        Origin[t] = (int)t;
    }
    for (int Pass = 0; Pass < MaxPasses; Pass++) {
      std::set<TetraRefine::EdgeKey> Marked;
      // the concave feature vertices (tet mesh indices) not touched
      std::set<int> SkipV;
      if (P.TopoSkipConcave) {
        std::vector<EdgeType> ConcaveTetraM;
        MapConcaveFeaturesOnTetraM(D, ConcaveTetraM);
        for (auto &E : ConcaveTetraM) {
          SkipV.insert(E.first);
          SkipV.insert(E.second);
        }
      }
      int NumE = TetraRefine::MarkInternalEdgesBetweenSurfaceVerts(
          D.PolyConnectivity, Marked, SkipV.empty() ? nullptr : &SkipV);
      int NumT = TetraRefine::MarkTetraWithTwoSurfaceFaces(
          D.PolyConnectivity, Marked, SkipV.empty() ? nullptr : &SkipV);
      int NumF = 0, NumFC = 0;
      if (P.TopoSplitBetweenFeatures && !D.Features.empty()) {
        std::vector<EdgeType> FeatTetraM;
        MapEdgesOnTetraM(D, D.Features, FeatTetraM, false);
        std::set<int> CornerV;
        {
          std::vector<EdgeType> CE;
          for (int c : D.Corners)
            if ((c >= 0) && (c < (int)D.SurfVertPos.size()))
              CE.push_back(EdgeType(c, c));
          std::vector<EdgeType> CT;
          MapEdgesOnTetraM(D, CE, CT, false);
          for (auto &E : CT)
            CornerV.insert(E.first);
        }
        // const std::set<int> *Skip = SkipV.empty() ? nullptr : &SkipV;
        // (the feature rules for all the features, concave or convex: no
        // skip of the concave vertices here)
        const std::set<int> *Skip = nullptr;
        NumF = TetraRefine::MarkSurfaceEdgesBetweenFeatureVerts(
            D.PolyConnectivity, FeatTetraM, Marked, Skip);
        NumFC = TetraRefine::MarkFeatureEdgesBetweenCorners(
            FeatTetraM, CornerV, Marked, Skip);
      }
      if (Marked.empty())
        break;
      std::vector<int> PassOrigin;
      int NumSplit = TetraRefine::SplitMarkedEdges<ScalarType>(
          D.VertPos, D.PolyConnectivity, Marked, Tracked,
          (TetOrigin != nullptr) ? &PassOrigin : nullptr);
      if (TetOrigin != nullptr) {
        std::vector<int> NewOrigin(PassOrigin.size());
        for (size_t t = 0; t < PassOrigin.size(); t++)
          NewOrigin[t] = Origin[PassOrigin[t]];
        Origin.swap(NewOrigin);
      }
      // the features of the tet mesh after the split (by position): the
      // next pass sees the midpoints on them
      // (as after the tetrahedralization: the surface of the tet mesh, the
      // features and the corners mapped on it by position)
      if (Pass + 1 < MaxPasses) {
        std::vector<CoordType> OldSurfPos = D.SurfVertPos;
        std::vector<EdgeType> OldFeatures = D.Features;
        std::vector<int> OldCorners = D.Corners;
        UpdateExternalMesh(D);
        UpdateFeaturesFrom(D, P, OldSurfPos, OldFeatures, OldCorners);
        UpdateFeaturesType(D);
      }
      std::cout << "Topological refinement (pass " << Pass + 1 << "): "
                << NumE << " internal edges between surface vertices, " << NumT
                << " tetras with two surface faces, " << NumF
                << " surface edges between feature vertices, " << NumFC
                << " feature edges between two corners, " << NumSplit
                << " edges split" << std::endl;
      Total += NumSplit;
      if (NumSplit == 0)
        break;
    }
    if (TetOrigin != nullptr)
      *TetOrigin = Origin;
    return Total;
  }

  // the tet mesh by TetGen (with the concave strips), then the topological
  // refinement, the surface and the features (by position) of the tet mesh.
  // Returns false if TetGen failed
  static bool Tetrahedralize(Data &D, const InitParam &P) {
    // if (!D.SurfTet.Run(D.SurfVertPos, D.SurfExtFace, D.ConcaveFeatures,
    //                    D.VertPos, D.PolyConnectivity))
    //   return false;
    // (the retry with -Y removed: the failure was an overlap of the strips,
    // fixed in ConcaveStrips, not something to hide)
    // if (!D.SurfTet.Run(D.SurfVertPos, D.SurfExtFace, D.ConcaveFeatures,
    //                    D.VertPos, D.PolyConnectivity)) {
    //   // RETRY preserving the surface (-Y): a remeshed planar region is
    //   // flat only up to ~1e-7 of the size, a strip continuing it meets its
    //   // triangles at tiny angles (almost coplanar facets) and the quality
    //   // refinement of TetGen fails (internal error splitting them); without
    //   // Steiner points on the input triangles it does not
    //   if (D.SurfTet.TP.PreserveSurface)
    //     return false;
    //   std::cout << "*** TetGen failed: retry preserving the surface (-Y)"
    //             << std::endl;
    //   D.SurfTet.TP.PreserveSurface = true;
    //   const bool Ok = D.SurfTet.Run(D.SurfVertPos, D.SurfExtFace,
    //                                 D.ConcaveFeatures, D.VertPos,
    //                                 D.PolyConnectivity);
    //   D.SurfTet.TP.PreserveSurface = false;
    //   if (!Ok)
    //     return false;
    // }
    if (!D.SurfTet.Run(D.SurfVertPos, D.SurfExtFace, D.ConcaveFeatures,
                       D.VertPos, D.PolyConnectivity))
      return false;
    // topological refinement (internal edges only: the surface is the same)
    TopologicalRefineTets(D, P);
    // (the features of the input surface, mapped by position below)
    std::vector<CoordType> OldSurfPos = D.SurfVertPos;
    std::vector<EdgeType> OldFeatures = D.Features;
    std::vector<int> OldCorners = D.Corners;
    UpdateExternalMesh(D);
    D.MeshBox.Init(D.VertPos);
    // the surface may have new vertices (Steiner points): features by
    // position
    UpdateFeaturesFrom(D, P, OldSurfPos, OldFeatures, OldCorners);
    UpdateFeaturesType(D);
    D.SurfaceOnly = false;
    D.MeshFromSurface = D.SurfTet.UseStrips;
    // the strips kept (positions) for the smoothing of the refinements
    D.ConcaveStripTris.clear();
    if (D.MeshFromSurface)
      for (auto &F : D.SurfTet.Strips.Faces)
        D.ConcaveStripTris.push_back({D.SurfTet.Strips.Vert[F[0]],
                                      D.SurfTet.Strips.Vert[F[1]],
                                      D.SurfTet.Strips.Vert[F[2]]});
    D.SurfTet.Clear();
    ResetField(D);
    if (P.SaveTetMesh && !P.SurfacePath.empty())
      SaveTetraMesh<ScalarType>(RemoveExtension(P.SurfacePath) + ".mesh",
                                D.VertPos, D.PolyConnectivity);
    return true;
  }

  // ------------------------------------------------------------------------
  // FIELD AND REFINEMENTS
  // ------------------------------------------------------------------------

  // the singularities of the field (positions and types)
  static void UpdateSingularities(Data &D) {
    GetFrameSingularities<ScalarType>(D.VertPos, D.TetraFrameField,
                                      D.PolyConnectivity, D.NextPoly,
                                      D.NextPolyF, D.FrameSingPos,
                                      D.FrameSingValue);
    // (check, after each step: where the singular edges change)
    std::cout << "** singular edges: " << D.FrameSingPos.size() << " ("
              << D.PolyConnectivity.size() << " tetras)" << std::endl;
  }

  // after a refinement (new vertices appended after NumOldVert): smoothing
  // of the new vertices (SmoothNew and RefineSmoothNew), frame positions,
  // surface, features (by position), vertex frames, singularities; the
  // graph must be built again
  static void AfterRefine(Data &D, const InitParam &P, size_t NumOldVert,
                          std::vector<EdgeType> &FeaturesTetraM,
                          bool SmoothNew = true) {
    if (SmoothNew && P.RefineSmoothNew && (D.VertPos.size() > NumOldVert))
      SmoothNewVertices(D, NumOldVert, FeaturesTetraM);
    // the frames do not change, only their position (barycenter: the
    // vertices may have been moved, smoothing or snaps)
    for (size_t t = 0; t < D.PolyConnectivity.size(); t++) {
      CoordType Bary(0, 0, 0);
      for (size_t j = 0; j < D.PolyConnectivity[t].size(); j++)
        Bary += D.VertPos[D.PolyConnectivity[t][j]];
      D.TetraFrameField[t].Pos =
          Bary / (ScalarType)D.PolyConnectivity[t].size();
    }
    // the mesh changed: surface, features and everything derived
    D.MeshBox.Init(D.VertPos);
    // (the features of the old surface, mapped by position below)
    std::vector<CoordType> OldSurfPos = D.SurfVertPos;
    std::vector<EdgeType> OldFeatures = D.Features;
    std::vector<int> OldCorners = D.Corners;
    UpdateExternalMesh(D);
    UpdateFeaturesFrom(D, P, OldSurfPos, OldFeatures, OldCorners);
    UpdateFeaturesType(D);
    InterpolateVertFrameFromElem(D.VertPos, D.PolyConnectivity,
                                 D.TetraFrameField, D.VertFrameField);
    D.HasFrameField = true;
    UpdateSingularities(D);
    ResetGraph(D);
  }

  // the same topological refinement after the field: the frames of the new
  // tetras from the tetras they come from (no smoothing: midpoints of
  // internal edges, the smoothing moved the ones on the concave planes off
  // the planes). Returns the number of split edges
  static int TopologicalRefineWithField(Data &D, const InitParam &P) {
    if (D.TetraFrameField.size() != D.PolyConnectivity.size())
      return 0;
    std::vector<EdgeType> FeaturesTetraM;
    MapFeaturesOnTetraM(D, FeaturesTetraM);
    size_t NumOldVert = D.VertPos.size();
    std::vector<int> TetOrigin;
    int NumSplit = TopologicalRefineTets(D, P, &TetOrigin, &FeaturesTetraM);
    if (NumSplit == 0)
      return 0;
    std::vector<FrameType> NewFrames(D.PolyConnectivity.size());
    for (size_t t = 0; t < D.PolyConnectivity.size(); t++)
      NewFrames[t] = D.TetraFrameField[TetOrigin[t]];
    D.TetraFrameField = NewFrames;
    AfterRefine(D, P, NumOldVert, FeaturesTetraM, false);
    return NumSplit;
  }

  // REFINEMENT AROUND VERTICES: all the edges of the tetras around the
  // given vertices split at their midpoint (the stars refined), the frames
  // of the new tetras from the tetras they come from, no smoothing (the new
  // vertices stay on the old edges: the foils and chains can be found again
  // by position). The graph must be built again. Returns the split edges
  // SPLIT OF THE GIVEN EDGES (pairs of tet mesh vertices), the frames of
  // the new tetras from the tetras they come from, the mesh updated
  // (AfterRefine, without smoothing); the graph must be built again.
  // Returns the number of split edges
  static int RefineEdges(Data &D, const InitParam &P,
                         const std::set<TetraRefine::EdgeKey> &Marked) {
    if (Marked.empty() ||
        (D.TetraFrameField.size() != D.PolyConnectivity.size()))
      return 0;
    std::vector<EdgeType> FeaturesTetraM;
    MapFeaturesOnTetraM(D, FeaturesTetraM);
    size_t NumOldVert = D.VertPos.size();
    std::vector<int> TetOrigin;
    int NumSplit = TetraRefine::SplitMarkedEdges<ScalarType>(
        D.VertPos, D.PolyConnectivity, Marked, &FeaturesTetraM, &TetOrigin);
    if (NumSplit == 0)
      return 0;
    std::vector<FrameType> NewFrames(D.PolyConnectivity.size());
    for (size_t t = 0; t < D.PolyConnectivity.size(); t++)
      NewFrames[t] = D.TetraFrameField[TetOrigin[t]];
    D.TetraFrameField = NewFrames;
    AfterRefine(D, P, NumOldVert, FeaturesTetraM, false);
    return NumSplit;
  }

  static int RefineAroundVerts(Data &D, const InitParam &P,
                               const std::set<int> &Verts) {
    if (Verts.empty() ||
        (D.TetraFrameField.size() != D.PolyConnectivity.size()))
      return 0;
    std::vector<int> TetIdx;
    for (size_t t = 0; t < D.PolyConnectivity.size(); t++)
      for (int v : D.PolyConnectivity[t])
        if (Verts.count(v) > 0) {
          TetIdx.push_back((int)t);
          break;
        }
    std::set<TetraRefine::EdgeKey> Marked;
    TetraRefine::MarkTetraEdges(D.PolyConnectivity, TetIdx, Marked);
    // (the split, the frames inherited: RefineEdges)
    // std::vector<EdgeType> FeaturesTetraM;
    // MapFeaturesOnTetraM(D, FeaturesTetraM);
    // size_t NumOldVert = D.VertPos.size();
    // std::vector<int> TetOrigin;
    // int NumSplit = TetraRefine::SplitMarkedEdges<ScalarType>(
    //     D.VertPos, D.PolyConnectivity, Marked, &FeaturesTetraM, &TetOrigin);
    // if (NumSplit == 0)
    //   return 0;
    // std::vector<FrameType> NewFrames(D.PolyConnectivity.size());
    // for (size_t t = 0; t < D.PolyConnectivity.size(); t++)
    //   NewFrames[t] = D.TetraFrameField[TetOrigin[t]];
    // D.TetraFrameField = NewFrames;
    // AfterRefine(D, P, NumOldVert, FeaturesTetraM, false);
    int NumSplit = RefineEdges(D, P, Marked);
    if (NumSplit == 0)
      return 0;
    std::cout << "** Refinement around " << Verts.size() << " vertices: "
              << TetIdx.size() << " tetras, " << NumSplit
              << " edges split, " << D.PolyConnectivity.size() << " tetras now"
              << std::endl;
    return NumSplit;
  }

  // THE TET MESH FOLLOWING THE SMOOTHED FOILS (FoilTetDeform): the external
  // surface smoothed on itself (reprojected, features along the features,
  // corners fixed, the vertices on the foils where the foils are), the
  // internal vertices by ARAP (folds allowed). InitPos (optional): the start
  // of the internal vertices (e.g. the harmonic deformation of the foils).
  // Out: Pos (deformed positions of the tet mesh), TetRot (rotation of each
  // tetra); D does not change. Returns the number of folded tetras
  static int DeformWithFoils(
      const Data &D, const std::vector<std::vector<CoordType>> &FoilVertices,
      const std::vector<std::vector<int>> &FoilVertOriginalIdx,
      const typename FoilTetDeform<ScalarType>::Param &FP,
      const std::vector<CoordType> *InitPos, std::vector<CoordType> &Pos,
      std::vector<typename FoilTetDeform<ScalarType>::QuatType> &TetRot,
      // the faces of the foils: with FP.FoilWeight > 0 the internal foil
      // vertices are attracted to the tangent planes of the foils (soft),
      // not fixed (see FoilTetDeform::Param::FoilWeight)
      const std::vector<std::vector<std::vector<int>>> *FoilFaces = nullptr) {
    typedef FoilTetDeform<ScalarType> FTD;
    const size_t N = D.VertPos.size();
    std::vector<char> OnFoil, OnSurf;
    std::vector<CoordType> FoilPos;
    FTD::FoilPositions(N, FoilVertices, FoilVertOriginalIdx, OnFoil, FoilPos);
    FTD::SurfaceVerts(D.PolyConnectivity, N, OnSurf);
    Pos = ((InitPos != nullptr) && (InitPos->size() == N)) ? *InitPos
                                                             : D.VertPos;
    // the surface: from the rest positions (the features are segments of
    // the rest surface)
    for (size_t v = 0; v < N; v++)
      if (OnSurf[v])
        Pos[v] = D.VertPos[v];
    std::vector<EdgeType> FeaturesTetraM;
    MapFeaturesOnTetraM(D, FeaturesTetraM);
    std::set<int> CornerV;
    CornersOnTetraM(D, CornerV, true);
    FTD::SmoothSurface(Pos, D.PolyConnectivity, OnFoil, FoilPos,
                       D.SurfVertPos, D.SurfExtFace, FeaturesTetraM, CornerV,
                       FP.SurfSteps);
    // the foils (also the internal vertices on them)
    // std::vector<char> Fixed(N, 0);
    // for (size_t v = 0; v < N; v++) {
    //   if (OnFoil[v])
    //     Pos[v] = FoilPos[v];
    //   Fixed[v] = OnFoil[v] || OnSurf[v];
    // }
    // SOFT FOILS: the internal foil vertices not fixed, one soft constraint
    // per foil through them: n . x = n . p (the tangent plane of the
    // smoothed foil, sliding along it allowed)
    const bool Soft = (FP.FoilWeight > 0) && (FoilFaces != nullptr);
    std::vector<std::vector<std::pair<CoordType, CoordType>>> Planes;
    if (Soft)
      FTD::FoilPlanes(N, FoilVertices, *FoilFaces, FoilVertOriginalIdx,
                      Planes);
    std::vector<char> Fixed(N, 0);
    // std::vector<Geo::LinearConstraint<ScalarType>> PlaneConstr;
    // for (size_t v = 0; v < N; v++) {
    //   if (OnFoil[v])
    //     Pos[v] = FoilPos[v];
    //   const bool SoftV = Soft && OnFoil[v] && !OnSurf[v] && !Planes[v].empty();
    //   Fixed[v] = (OnFoil[v] && !SoftV) || OnSurf[v];
    //   if (!SoftV)
    //     continue;
    //   for (const auto &Pl : Planes[v]) {
    //     Geo::LinearConstraint<ScalarType> C;
    //     for (int k = 0; k < 3; k++)
    //       C.LHSide.push_back(Geo::VarTerm<ScalarType>((int)v, k, Pl.second.cV(k)));
    //     C.RHSide = Geo::Dot(Pl.second, Pl.first);
    //     C.Weight = FP.FoilWeight;
    //     PlaneConstr.push_back(C);
    //   }
    // }
    // the valence of each vertex (the weight of the planes is relative to
    // the ARAP row of the vertex)
    std::vector<std::vector<int>> Star;
    Geo::FindVertexStar(D.PolyConnectivity, N, Star);
    std::vector<char> SoftV(N, 0);
    std::vector<ScalarType> VW(N, 0);
    for (size_t v = 0; v < N; v++) {
      if (OnFoil[v])
        Pos[v] = FoilPos[v];
      SoftV[v] = Soft && OnFoil[v] && !OnSurf[v] && !Planes[v].empty();
      Fixed[v] = (OnFoil[v] && !SoftV[v]) || OnSurf[v];
      // if (SoftV[v])
      //   VW[v] = FP.FoilWeight * (ScalarType)std::max<size_t>(1, Star[v].size());
      // (the position: FoilAttach, halved in the rounds)
      if (SoftV[v])
        VW[v] = FP.FoilAttach * (ScalarType)std::max<size_t>(1, Star[v].size());
    }
    // the shape of the smoothed foils (FoilWeight, never changed)
    std::vector<Geo::LinearConstraint<ScalarType>> ShapeConstr;
    if (Soft) {
      std::vector<ScalarType> SW(N, 0);
      for (size_t v = 0; v < N; v++)
        if (SoftV[v])
          SW[v] =
              FP.FoilWeight * (ScalarType)std::max<size_t>(1, Star[v].size());
      FTD::FoilShapeConstraints(N, FoilVertices, *FoilFaces,
                                FoilVertOriginalIdx, SoftV, SW, ShapeConstr);
    }
    auto BuildPlaneConstr = [&]() {
      std::vector<Geo::LinearConstraint<ScalarType>> PC;
      for (size_t v = 0; v < N; v++)
        if (SoftV[v])
          for (const auto &Pl : Planes[v]) {
            Geo::LinearConstraint<ScalarType> C;
            for (int k = 0; k < 3; k++)
              C.LHSide.push_back(
                  Geo::VarTerm<ScalarType>((int)v, k, Pl.second.cV(k)));
            C.RHSide = Geo::Dot(Pl.second, Pl.first);
            C.Weight = VW[v];
            PC.push_back(C);
          }
      PC.insert(PC.end(), ShapeConstr.begin(), ShapeConstr.end());
      return PC;
    };
    // ARAP of the library (Geo::ARAP): the fixed vertices and their positions,
    // started from Pos (the harmonic deformation if given)
    std::vector<int> FixedIdx;
    std::vector<CoordType> FixPos;
    for (size_t v = 0; v < N; v++)
      if (Fixed[v]) {
        FixedIdx.push_back((int)v);
        FixPos.push_back(Pos[v]);
      }
    // Geo::ARAP<ScalarType> Arap;
    std::vector<std::vector<ScalarType>> Weights;
    if (FP.ArapUniform) {
      std::vector<std::vector<int>> Kernel;
      Geo::FindVertexStar(D.PolyConnectivity, N, Kernel);
      Weights.resize(N);
      for (size_t v = 0; v < N; v++)
        Weights[v].assign(Kernel[v].size(), (ScalarType)1);
    }
    // Arap.Init(D.VertPos, D.PolyConnectivity, FixedIdx, {}, Weights);
    // Arap.Init(D.VertPos, D.PolyConnectivity, FixedIdx, PlaneConstr, Weights);
    // Arap.IterateUntilConvergence(Pos, FixPos,
    //                              D.MeshBox.Diag() * FP.ArapConverge,
    //                              FP.ArapIter, true, true, false);
    // ROUNDS (soft foils): ARAP, then the weight of the foil vertices of the
    // crushed tetras halved, ARAP again from the same start
    const std::vector<CoordType> StartPos = Pos;
    const int Rounds = Soft ? std::max(1, FP.SoftRounds) : 1;
    std::unique_ptr<Geo::ARAP<ScalarType>> ArapPtr;
    int NumCrushed = 0, NumRelaxed = 0;
    for (int r = 0; r < Rounds; r++) {
      ArapPtr.reset(new Geo::ARAP<ScalarType>());
      ArapPtr->Init(D.VertPos, D.PolyConnectivity, FixedIdx,
                    BuildPlaneConstr(), Weights);
      Pos = StartPos;
      ArapPtr->IterateUntilConvergence(Pos, FixPos,
                                       D.MeshBox.Diag() * FP.ArapConverge,
                                       FP.ArapIter, false, true, false);
      if (!Soft)
        break;
      // the crushed tetras: their soft vertices weaker
      std::set<int> Weaken;
      NumCrushed = 0;
      for (auto &T : D.PolyConnectivity) {
        ScalarType V0 = FTD::Det(D.VertPos[T[0]], D.VertPos[T[1]],
                                 D.VertPos[T[2]], D.VertPos[T[3]]);
        if (V0 == 0)
          continue;
        ScalarType V1 = FTD::Det(Pos[T[0]], Pos[T[1]], Pos[T[2]], Pos[T[3]]);
        if (V1 / V0 >= FP.MinVolRatio)
          continue;
        NumCrushed++;
        for (int x : T)
          if (SoftV[x])
            Weaken.insert(x);
      }
      if (Weaken.empty() || (r + 1 == Rounds))
        break;
      for (int x : Weaken)
        VW[x] *= (ScalarType)0.5;
      NumRelaxed += (int)Weaken.size();
    }
    Geo::ARAP<ScalarType> &Arap = *ArapPtr;
    if (Soft)
      std::cout << "** Soft foils: " << NumRelaxed
                << " foil vertices relaxed, " << NumCrushed
                << " tetras still under the volume ratio **" << std::endl;
    // the rotations of the vertices, then of the tetras
    std::vector<Eigen::Matrix3<ScalarType>> VR;
    Arap.GetRotations(Pos, VR);
    std::vector<typename FTD::QuatType> VertRot(N);
    for (size_t v = 0; v < N; v++) {
      Eigen::Quaternion<ScalarType> q(VR[v]);
      VertRot[v] = typename FTD::QuatType{q.w(), q.x(), q.y(), q.z()};
    }
    FTD::TetRotations(D.PolyConnectivity, VertRot, TetRot);
    // the folded tetras (orientation changed)
    int NumFold = 0;
    for (auto &T : D.PolyConnectivity) {
      ScalarType V0 = FTD::Det(D.VertPos[T[0]], D.VertPos[T[1]],
                               D.VertPos[T[2]], D.VertPos[T[3]]);
      ScalarType V1 =
          FTD::Det(Pos[T[0]], Pos[T[1]], Pos[T[2]], Pos[T[3]]);
      if (V0 * V1 <= 0)
        NumFold++;
    }
    std::cout << "** Tet mesh following the foils (surface smoothed, ARAP"
              << (Soft ? ", soft foils" : "") << "): " << NumFold
              << " folded tetras of " << D.PolyConnectivity.size()
              << std::endl;
    return NumFold;
  }

  // the corners (D.Corners, surface vertices) as tet mesh vertices
  // Tolerant: also the closest vertex within a tolerance (for the
  // smoothing; the rules on the graph: exact, as before)
  static void CornersOnTetraM(const Data &D, std::set<int> &CornerV,
                              const bool Tolerant = false) {
    CornerV.clear();
    std::map<CoordType, int> PosIdx;
    for (size_t i = 0; i < D.VertPos.size(); i++)
      PosIdx[D.VertPos[i]] = (int)i;
    for (int c : D.Corners) {
      if ((c < 0) || (c >= (int)D.SurfVertPos.size()))
        continue;
      auto It = PosIdx.find(D.SurfVertPos[c]);
      // if (It != PosIdx.end())
      //   CornerV.insert(It->second);
      if (It != PosIdx.end()) {
        CornerV.insert(It->second);
        continue;
      }
      if (!Tolerant)
        continue;
      // (not exactly there: the closest vertex within a tolerance, the
      // positions of the tet mesh may differ a little from the surface)
      const ScalarType Tol = D.MeshBox.Diag() * (ScalarType)1e-4;
      int Best = -1;
      ScalarType BestD = Tol;
      for (size_t i = 0; i < D.VertPos.size(); i++) {
        ScalarType Dd = (D.VertPos[i] - D.SurfVertPos[c]).Norm();
        if (Dd < BestD) {
          BestD = Dd;
          Best = (int)i;
        }
      }
      if (Best >= 0)
        CornerV.insert(Best);
    }
  }

  // NEW TET MESH FROM THE SURFACE AND THE FOILS: the tet mesh deformed with
  // the foils (DeformWithFoils), its external surface and the foils as the
  // PLC of TetGen (the foils as internal constraints, marker
  // FoilTetDeform::FoilMarker + i), the new mesh in D; the features by
  // position (the deformed old ones), the foils on the new mesh (FoilVertices,
  // FoilFaces, FoilVertOriginalIdx replaced: the new vertices). Field:
  // TransferField the frames of the deformed old tetras (rotated with
  // them), otherwise none (to compute again). The graph must be built
  // again. Deformed (optional): the deformed old tet mesh positions.
  // Returns false if TetGen failed (D unchanged)
  static bool RemeshWithFoils(
      Data &D, const InitParam &P,
      std::vector<std::vector<CoordType>> &FoilVertices,
      std::vector<std::vector<std::vector<int>>> &FoilFaces,
      std::vector<std::vector<int>> &FoilVertOriginalIdx,
      const typename FoilTetDeform<ScalarType>::Param &FP,
      const std::vector<CoordType> *InitPos, const bool TransferField,
      std::vector<CoordType> *Deformed = nullptr) {
    typedef FoilTetDeform<ScalarType> FTD;
    if (D.PolyConnectivity.empty() || FoilFaces.empty())
      return false;
    std::vector<CoordType> Pos;
    std::vector<typename FTD::QuatType> TetRot;
    DeformWithFoils(D, FoilVertices, FoilVertOriginalIdx, FP, InitPos, Pos,
                    TetRot);
    if (Deformed != nullptr)
      *Deformed = Pos;
    // the PLC and TetGen
    std::vector<CoordType> PV;
    std::vector<std::vector<int>> PF;
    std::vector<int> PM, PlcToTet;
    FTD::BuildPLC(Pos, D.PolyConnectivity, FoilFaces, FoilVertOriginalIdx, PV,
                  PF, PM, PlcToTet);
    std::vector<CoordType> V;
    std::vector<std::vector<int>> T, OF;
    std::vector<int> OM;
    std::string Msg;
    if (!Geo::TetGenInterface<ScalarType>::Tetrahedralize(
            PV, PF, PM, D.SurfTet.TP, V, T, &OF, &OM, &Msg)) {
      std::cout << "*** Remesh with the foils: TetGen failed " << Msg
                << std::endl;
      return false;
    }
    // what is needed of the old mesh
    std::vector<EdgeType> OldFeat;
    MapFeaturesOnTetraM(D, OldFeat);
    std::set<int> CornerS;
    CornersOnTetraM(D, CornerS);
    std::vector<int> OldCorners(CornerS.begin(), CornerS.end());
    std::vector<std::vector<int>> OldTetra = D.PolyConnectivity;
    std::vector<FrameType> OldFrames = D.TetraFrameField;
    const bool HadField =
        D.HasFrameField && (OldFrames.size() == OldTetra.size());
    // the new mesh
    D.VertPos = V;
    D.PolyConnectivity = T;
    UpdateExternalMesh(D);
    D.MeshBox.Init(D.VertPos);
    // the features: the old ones at the deformed positions (the new surface
    // is the deformed old one, split where TetGen added points)
    UpdateFeaturesFrom(D, P, Pos, OldFeat, OldCorners);
    UpdateFeaturesType(D);
    // (the strips were on the old geometry)
    D.ConcaveStripTris.clear();
    if (TransferField && HadField) {
      int NumOut = FTD::TransferFrames(Pos, OldTetra, OldFrames, TetRot,
                                       D.VertPos, D.PolyConnectivity,
                                       D.TetraFrameField);
      std::cout << "Field transferred (" << NumOut
                << " new tetras outside the deformed old ones)" << std::endl;
      InterpolateVertFrameFromElem(D.VertPos, D.PolyConnectivity,
                                   D.TetraFrameField, D.VertFrameField);
      D.HasFrameField = true;
      UpdateSingularities(D);
      ResetGraph(D);
    } else
      ResetField(D);
    // the foils on the new mesh
    const size_t NumFoils = FoilFaces.size();
    FTD::FoilsFromMarkers(D.VertPos, OF, OM, NumFoils, FoilVertices,
                          FoilFaces, FoilVertOriginalIdx);
    std::cout << "** Remesh with the foils: " << D.VertPos.size()
              << " vertices, " << D.PolyConnectivity.size() << " tetras, "
              << NumFoils << " foils" << std::endl;
    return true;
  }

  // EXPORT for the extraction tools: the tet mesh (<Base>.mesh, MEDIT) and
  // the frame field (<Base>_frames.txt: one tetra per line, its barycenter
  // and the three directions, 12 numbers) and, if given, the foils
  // (<Base>_foils.txt: per line the foil and the three tet mesh vertices of
  // a face). Returns false if a file could not be written
  static bool ExportTetField(
      const Data &D, const std::string &Base,
      const std::vector<std::vector<std::vector<int>>> *FoilFaces = nullptr,
      const std::vector<std::vector<int>> *FoilVertOriginalIdx = nullptr) {
    SaveTetraMesh<ScalarType>(Base + ".mesh", D.VertPos, D.PolyConnectivity);
    if (D.TetraFrameField.size() == D.PolyConnectivity.size()) {
      std::ofstream F(Base + "_frames.txt");
      if (!F)
        return false;
      F.precision(17);
      F << D.PolyConnectivity.size() << "\n";
      for (size_t t = 0; t < D.PolyConnectivity.size(); t++) {
        CoordType B(0, 0, 0);
        for (int v : D.PolyConnectivity[t])
          B += D.VertPos[v];
        B /= (ScalarType)D.PolyConnectivity[t].size();
        F << B.X << " " << B.Y << " " << B.Z;
        for (int k = 0; k < 3; k++)
          F << " " << D.TetraFrameField[t].D[k].X << " "
            << D.TetraFrameField[t].D[k].Y << " "
            << D.TetraFrameField[t].D[k].Z;
        F << "\n";
      }
    }
    if ((FoilFaces != nullptr) && (FoilVertOriginalIdx != nullptr)) {
      std::ofstream F(Base + "_foils.txt");
      if (!F)
        return false;
      for (size_t i = 0;
           (i < FoilFaces->size()) && (i < FoilVertOriginalIdx->size()); i++)
        for (auto &Fc : (*FoilFaces)[i]) {
          F << i;
          for (int v : Fc)
            F << " "
              << (((v >= 0) && (v < (int)(*FoilVertOriginalIdx)[i].size()))
                      ? (*FoilVertOriginalIdx)[i][v]
                      : -1);
          F << "\n";
        }
    }
    std::cout << "Exported " << Base << ".mesh" << " (+ _frames.txt"
              << (FoilFaces != nullptr ? ", _foils.txt" : "") << ")"
              << std::endl;
    return true;
  }

  // refinement around the singular lines (field inherited)
  static void RefineAroundSing(Data &D, const InitParam &P) {
    std::vector<EdgeType> FeaturesTetraM;
    MapFeaturesOnTetraM(D, FeaturesTetraM);
    size_t NumOldVert = D.VertPos.size();
    FrameFieldRefiner<ScalarType>::RefineAroundSingularities(
        D.VertPos, D.PolyConnectivity, FeaturesTetraM, D.TetraFrameField,
        P.RefineSingRings);
    AfterRefine(D, P, NumOldVert, FeaturesTetraM);
  }

  // refinement around the singular lines near the concave features, then
  // the planes of the two sheets of each concave edge (field inherited)
  static void RefineAtConcave(Data &D, const InitParam &P) {
    std::vector<EdgeType> ConcaveTetraM;
    MapConcaveFeaturesOnTetraM(D, ConcaveTetraM);
    if (ConcaveTetraM.empty()) {
      std::cout << "** No concave feature **" << std::endl;
      return;
    }
    if (P.RefineSingNearConcave) {
      std::vector<EdgeType> FeaturesTetraM;
      MapFeaturesOnTetraM(D, FeaturesTetraM);
      size_t NumOldVert = D.VertPos.size();
      int NumSplit =
          FrameFieldRefiner<ScalarType>::RefineAroundSingularitiesNearEdges(
              D.VertPos, D.PolyConnectivity, FeaturesTetraM,
              D.TetraFrameField, P.RefineSingRings, ConcaveTetraM,
              P.ConcaveSingDist);
      if (NumSplit > 0)
        AfterRefine(D, P, NumOldVert, FeaturesTetraM);
      MapConcaveFeaturesOnTetraM(D, ConcaveTetraM);
    }
    std::vector<EdgeType> FeaturesTetraM;
    MapFeaturesOnTetraM(D, FeaturesTetraM);
    size_t NumOldVert = D.VertPos.size();
    int Rounds = D.NMRefiner.RefineConcave(D.VertPos, D.PolyConnectivity,
                                           FeaturesTetraM, D.TetraFrameField,
                                           ConcaveTetraM);
    // the new vertices must stay on the planes: no smoothing
    if (Rounds > 0)
      AfterRefine(D, P, NumOldVert, FeaturesTetraM, false);
  }

  // THE FIELD (SPH or iterative) with the refinements of the parameters:
  // custom refine (the refiner computes the field), topological refine,
  // the concave planes (not for a tet mesh made from a surface)
  static void ComputeField(Data &D, const InitParam &P, bool SPH = true) {
    if (P.CustomRefine) {
      std::vector<EdgeType> FeaturesTetraM;
      MapFeaturesOnTetraM(D, FeaturesTetraM);
      typename FrameFieldRefiner<ScalarType>::Param RP;
      RP.Method = SPH ? FrameFieldRefiner<ScalarType>::FM_SPH
                      : FrameFieldRefiner<ScalarType>::FM_Iterative;
      RP.MinSingularGap = P.RefineMinGap;
      RP.MaxRounds = P.RefineMaxRounds;
      RP.OnlyPathEdges = P.RefineOnlyPaths;
      RP.RecomputeField = P.RefineRecomputeField;
      RP.DetectFolds = P.RefineDetectFolds;
      size_t NumOldVert = D.VertPos.size();
      FrameFieldRefiner<ScalarType>::Run(D.VertPos, D.PolyConnectivity,
                                         FeaturesTetraM, D.TetraFrameField,
                                         RP);
      AfterRefine(D, P, NumOldVert, FeaturesTetraM);
    } else {
      ComputeFrameParam<ScalarType> FrameParam;
      MapFeaturesOnTetraM(D, FrameParam.SurfaceFeatures);
      if (SPH)
        ComputeFrameSH<ScalarType>(D.VertPos, D.PolyConnectivity,
                                   D.TetraFrameField, FrameParam);
      else
        ComputeFrame<ScalarType>(D.VertPos, D.PolyConnectivity,
                                 D.TetraFrameField, FrameParam);
      InterpolateVertFrameFromElem(D.VertPos, D.PolyConnectivity,
                                   D.TetraFrameField, D.VertFrameField);
      D.HasFrameField = true;
      UpdateSingularities(D);
      // the graph was built on the old field
      ResetGraph(D);
    }
    // topological refinement (the custom refine may split surface edges)
    if (P.TopologicalRefine)
      TopologicalRefineWithField(D, P);
    if (P.RefineConcaveAfterFrame && !D.MeshFromSurface)
      RefineAtConcave(D, P);
  }

  // ------------------------------------------------------------------------
  // GRAPH
  // ------------------------------------------------------------------------

  // the M3 graph of the internal faces on the current field
  static void BuildGraph(Data &D, const InitParam &P) {
    // find the internal faces mesh
    std::cout << "** Extracting Internal Faces **" << std::endl;
    Tetra::TetraInternalFaces<ScalarType>(D.VertPos, D.PolyConnectivity,
                                          D.TetraInternalFaces, D.FT,
                                          D.FTIndex);
    std::cout << "extracted " << D.TetraInternalFaces.size() << " faces"
              << std::endl;
    // interpolate the frame field
    std::cout << "** Interpolating Field **" << std::endl;
    assert(D.TetraFrameField.size() == D.PolyConnectivity.size());
    InterpolateFrameFromAdj(D.FT, D.TetraFrameField,
                            D.InternalFacesFrameField);
    InitFrameFieldPosFromFaceBary(D.VertPos, D.TetraInternalFaces,
                                  D.InternalFacesFrameField);
    assert(D.InternalFacesFrameField.size() == D.FT.size());
    std::cout << "** Intitialize M3 Graph **" << std::endl;
    // (no zone of the switch arcs: they can be needed anywhere)
    const std::set<int> *DevZonePtr = nullptr;
    // the singular edges
    std::vector<std::vector<EdgeType>> SingE;
    GetPolylineVertFromSing(D.PolyConnectivity, D.FrameSingPos, SingE);
    // the singular vertices (start of the candidate switch lines)
    std::set<int> SwitchSingVerts;
    if (P.DeviationArcs && P.SwitchFromSing)
      for (auto &L : SingE)
        for (auto &E : L) {
          SwitchSingVerts.insert(E.first);
          SwitchSingVerts.insert(E.second);
        }
    // and from the vertices of the concave features (the walks start on
    // the faces around them, as from the singular vertices)
    if (P.DeviationArcs && P.SwitchFromSing && P.SwitchFromConcave) {
      size_t B = SwitchSingVerts.size();
      for (const EdgeType &E : D.ConcaveFeatures) {
        SwitchSingVerts.insert(E.first);
        SwitchSingVerts.insert(E.second);
      }
      std::cout << "Switch candidates from the concave features: "
                << (SwitchSingVerts.size() - B) << " vertices more"
                << std::endl;
    }
    // the end vertices of the switch lines (switch topology): surface and
    // singular vertices
    {
      std::set<int> EndV;
      std::vector<EdgeType> ExtEdges;
      Tetra::FFExternalEdges(D.PolyConnectivity, ExtEdges);
      for (auto &E : ExtEdges) {
        EndV.insert(E.first);
        EndV.insert(E.second);
      }
      D.SingularVerts.clear();
      for (auto &L : SingE)
        for (auto &E : L) {
          EndV.insert(E.first);
          EndV.insert(E.second);
          D.SingularVerts.insert(E.first);
          D.SingularVerts.insert(E.second);
        }
      D.SwitchEndVerts.assign(EndV.begin(), EndV.end());
    }
    // the cleanup of the construction sees the switches only if used
    D.Graph.DeviationActive = P.DeviationArcs;
    Geo::M3LabelGraphInitialize<ScalarType>::InitM3(
        D.Graph, D.VertPos, D.TetraInternalFaces, D.SurfVertPos,
        D.SurfExtFace, D.InternalFacesFrameField, P.DisableOpp,
        D.ConvexFeatures, D.ConcaveFeatures, P.ChainSingularEdges,
        P.ChainAllEdges,
        // (built only if used at the build; turned off later without a
        // rebuild, see DeviationActive)
        P.DeviationArcs, DevZonePtr,
        // candidate switch lines from the singular vertices
        (P.DeviationArcs && P.SwitchFromSing && !SwitchSingVerts.empty())
            ? &SwitchSingVerts
            : nullptr,
        // only along the walks
        // P.SwitchSideEdges);
        P.SwitchSideEdges,
        // the precomputed switch paths from the concave chains and the
        // singular curves (to the surface or the singularities)
        // P.DeviationArcs && P.SwitchPaths, &D.SingularVerts, P.SwitchPathMin,
        // P.SwitchPathStep);
        // (also to and from the singular curves)
        P.DeviationArcs && P.SwitchPaths, &SingE, P.SwitchPathMin,
        P.SwitchPathStep);
    std::cout << "Check 0 " << std::endl;
    D.Graph.CheckConsistency();
    if ((P.IncreaseWThr < 1) && (P.IncreaseWThr > 0))
      Geo::LabelGraphFuctions<ScalarType>::WeightNodeLowQuality(
          D.Graph, P.IncreaseWThr, 2);
    if (P.DeactivateTangent) {
      std::cout << "** Deactivate M3 Graph Tangent Nodes **" << std::endl;
      Geo::LabelGraphFuctions<ScalarType>::DeactivateTangentNodes(D.Graph);
    }
    D.Graph.CheckConsistency();
    if (P.DeactivateEmptyLabel) {
      std::cout << "** Deactivate M3 Graph Empty Label Nodes **" << std::endl;
      Geo::LabelGraphFuctions<ScalarType>::DisableInternalNodesWithEmptyLabels(
          D.Graph);
    }
    D.Graph.CheckConsistency();
    if (P.DeactivateDeadEnds) {
      std::cout << "** Removing Dead Ends **" << std::endl;
      Geo::LabelGraphFuctions<ScalarType>::DeactivateInternalDeadEnds(D.Graph);
    }
    // nodes tangent to the singular lines (after the cleanup, no
    // propagation)
    D.GraphPrep.DisableSingularities(D.Graph, D.VertPos, D.PolyConnectivity,
                                     D.TetraFrameField, D.FrameSingPos,
                                     D.TetraInternalFaces,
                                     D.InternalFacesFrameField);
    // the concave nodes disabled by the construction are enabled again
    // BEFORE the check (the check sees them, the repair can add their
    // missing links, the cascade does not disable them), then the strips of
    // faces between consecutive concave nodes
    if (P.ConnectConcaveStrips) {
      Geo::LabelGraphFuctions<ScalarType>::ReactivateNodesOnConcaveFeatures(
          D.Graph);
      Geo::M3LabelGraphInitialize<ScalarType>::ConnectConcaveStrips(
          D.Graph, D.TetraInternalFaces);
    }
    D.Graph.CheckConsistency();
    D.HasGraph = true;
    D.HasCheckedGraph = false;
    D.NonManifoldNodev.clear();
  }

  // the graph built again and checked
  static void RebuildGraphAndCheck(Data &D, const InitParam &P) {
    BuildGraph(D, P);
    D.Connectivity.Init();
    D.Connectivity.GetNonManfoldNodes(D.NonManifoldNodev);
    D.HasCheckedGraph = true;
  }

  // rounds of: split the edges where the planes of the failing pairs cross
  // them, rebuild the graph, check (the check of the current graph is used
  // for the first round). The new vertices are not smoothed: they must
  // stay on the planes
  static void RefineNonManifold(Data &D, const InitParam &P, int MaxRounds) {
    auto t0 = std::chrono::steady_clock::now();
    if (!D.HasCheckedGraph)
      RebuildGraphAndCheck(D, P);
    for (int r = 0; r < MaxRounds; r++) {
      std::cout << "** Non manifold refine, round " << r << " **" << std::endl;
      std::map<TetraRefine::EdgeKey, ScalarType> SplitT;
      D.NMRefiner.ComputeSplits(D.VertPos, D.PolyConnectivity,
                                D.TetraInternalFaces,
                                D.InternalFacesFrameField, D.Connectivity,
                                SplitT);
      if (SplitT.empty())
        break;
      std::vector<EdgeType> FeaturesTetraM;
      MapFeaturesOnTetraM(D, FeaturesTetraM);
      size_t NumOldVert = D.VertPos.size();
      M3GraphNonManifoldRefiner<ScalarType>::Refine(
          D.VertPos, D.PolyConnectivity, FeaturesTetraM, D.TetraFrameField,
          SplitT);
      AfterRefine(D, P, NumOldVert, FeaturesTetraM, false);
      RebuildGraphAndCheck(D, P);
    }
    std::cout << "** Non manifold refine done in "
              << std::chrono::duration<double>(
                     std::chrono::steady_clock::now() - t0)
                     .count()
              << " s **" << std::endl;
  }

  // CHECK + REPAIR of the connectivity: repair by links or refinement,
  // concave nodes protected, strips and joint half disks of the concave
  // chains (the vertices without one in ConcaveImpossibleVerts)
  static void CheckAndRepair(Data &D, const InitParam &P) {
    // vertices of the concave features: around them all the nodes and arcs
    // are enabled, the pairs of consecutive concave nodes are registered
    // for the protection of their joint half disks in the cascade (again
    // after a refinement: the graph is rebuilt, node ids change); after
    // the check only the ones used by the joint half disks are kept
    std::vector<int> ZoneEnabled;
    auto SetConcaveZone = [&]() {
      D.Connectivity.ProtectedNodes.clear();
      if (P.ConnectConcaveStrips) {
        D.Connectivity.ProtectedNodes.insert(D.Graph.NodesOnConcaveE.begin(),
                                             D.Graph.NodesOnConcaveE.end());
        D.Connectivity.ProtectedNodes.insert(
            D.Graph.NodesOnConcaveEByV.begin(),
            D.Graph.NodesOnConcaveEByV.end());
      }
      D.Connectivity.JointPairs.clear();
      if (!P.ConnectConcaveStrips || !P.ConcaveZoneAll)
        return;
      std::set<int> ConcaveVerts;
      std::vector<EdgeType> ConcaveTetraM;
      MapConcaveFeaturesOnTetraM(D, ConcaveTetraM);
      for (auto &E : ConcaveTetraM) {
        ConcaveVerts.insert(E.first);
        ConcaveVerts.insert(E.second);
      }
      if (ConcaveVerts.empty())
        return;
      Geo::LabelGraphFuctions<ScalarType>::EnableAllAroundVerts(
          D.Graph, D.TetraInternalFaces, ConcaveVerts, nullptr, &ZoneEnabled);
      PrepareM3GraphForTracing<ScalarType>::ConcaveJointPairs(
          D.Graph, D.TetraInternalFaces, ConcaveVerts,
          D.Connectivity.JointPairs);
    };
    auto CleanConcaveZone = [&]() {
      if (!ZoneEnabled.empty())
        D.Connectivity.KeepOnlyJointDiskNodes(ZoneEnabled);
      ZoneEnabled.clear();
    };
    SetConcaveZone();
    D.Connectivity.Init();
    CleanConcaveZone();
    D.Connectivity.GetNonManfoldNodes(D.NonManifoldNodev);
    D.HasCheckedGraph = true;
    // the nodes still failing are always disabled at the end, except the
    // concave nodes (a concave chain cannot be interrupted)
    D.GraphPrep.P.DisableNonManifold = true;
    std::vector<EdgeType> Unrepaired;
    if (P.RepairMode == RepairByLinks) {
      // links, singular nodes where needed (if disabled), cascade, final
      // check (if the flag is set)
      D.GraphPrep.Repair(D.Connectivity);
      Unrepaired = D.GraphPrep.UnrepairedPairs;
    } else {
      // split the tetras around the failing pairs (graph rebuilt and
      // checked at each round), then the cascade on what still fails
      RefineNonManifold(D, P, P.NMRefineRounds);
      // graph rebuilt: zone and pairs again, then the check
      SetConcaveZone();
      D.Connectivity.Init();
      CleanConcaveZone();
      D.Connectivity.GetNonManfoldNodes(Unrepaired);
      std::cout << "** Repair: " << Unrepaired.size()
                << " non manifold pairs not repaired **" << std::endl;
      D.Connectivity.DisableNonManifoldCascade(20, true);
      if (D.GraphPrep.P.ProtectedRepairRounds > 0)
        D.Connectivity.RepairProtectedFailing(
            D.GraphPrep.P.ProtectedRepairRounds);
      if (D.GraphPrep.P.FinalFullCheck) {
        std::cout << "** Final full check **" << std::endl;
        D.Connectivity.Init();
      }
    }
    // after the cascade the failing nodes are disabled: the ones the
    // repair could not fix are shown, plus any still failing at the final
    // check
    std::vector<EdgeType> StillFailing;
    D.Connectivity.GetNonManfoldNodes(StillFailing);
    PrintStillFailing(D, StillFailing);
    std::cout << "** After the repair: " << StillFailing.size()
              << " non manifold pairs (shown: " << Unrepaired.size()
              << " not repaired, then disabled) **" << std::endl;
    D.NonManifoldNodev = Unrepaired;
    D.NonManifoldNodev.insert(D.NonManifoldNodev.end(), StillFailing.begin(),
                              StillFailing.end());
    // the cascade can have disabled pieces of the concave strips (the
    // strips can enable nodes and arcs again)
    if (P.ConnectConcaveStrips)
      Geo::M3LabelGraphInitialize<ScalarType>::ConnectConcaveStrips(
          D.Graph, D.TetraInternalFaces);
    // one half disk around each shared vertex containing both concave
    // nodes; the vertices without one are collected (FixConcaveJoints)
    PrepareM3GraphForTracing<ScalarType>::CheckConcaveJointDisks(
        D.Graph, D.TetraInternalFaces, D.Connectivity, &D.ConcaveBadJoint,
        true, &D.ConcaveImpossibleVerts);
    // no foil through the corners of the input mesh
    if (P.DisableMeshCorners)
      DisableCornerFaces(D);
  }

  // THE CORNERS OF THE INPUT MESH (D.Corners): every node of every face
  // through one of them disabled (no foil through a corner), the concave
  // nodes kept (a chain ending at a corner). Returns the nodes disabled
  static int DisableCornerFaces(Data &D) {
    std::set<int> CornerV;
    CornersOnTetraM(D, CornerV);
    // (not the corners on the concave features: a concave chain starting or
    // ending there needs the faces around it, otherwise its foil cannot
    // leave the chain and nothing is traced)
    {
      std::vector<EdgeType> ConcT;
      MapConcaveFeaturesOnTetraM(D, ConcT);
      for (auto &E : ConcT) {
        CornerV.erase(E.first);
        CornerV.erase(E.second);
      }
    }
    if (CornerV.empty())
      return 0;
    std::set<int> Concave(D.Graph.NodesOnConcaveE.begin(),
                          D.Graph.NodesOnConcaveE.end());
    int Num = 0;
    for (size_t f = 0; f < D.TetraInternalFaces.size(); f++) {
      bool Has = false;
      for (int v : D.TetraInternalFaces[f])
        Has = Has || (CornerV.count(v) > 0);
      if (!Has)
        continue;
      for (int dd = 0; dd < 3; dd++) {
        int n = Field::FrameFieldM3Graph::NodeOfElemDir((int)f, dd);
        if ((n < 0) || (n >= (int)D.Graph.NumNodes()) ||
            (Concave.count(n) > 0) || !D.Graph.IsEnabled(n))
          continue;
        D.Graph.DisableNode(n);
        Num++;
      }
    }
    std::cout << "** Corners of the mesh: " << CornerV.size() << " vertices, "
              << Num << " nodes disabled (no foil through them) **"
              << std::endl;
    return Num;
  }

  // the vertices of the concave chains without a joint half disk get the
  // planes of the concave sides through them (refinement, field
  // inherited), then the graph is built again and checked / repaired.
  // Returns false if there was nothing to refine
  static bool FixConcaveJoints(Data &D, const InitParam &P) {
    std::vector<EdgeType> ConcaveTetraM;
    MapConcaveFeaturesOnTetraM(D, ConcaveTetraM);
    if (ConcaveTetraM.empty() || D.ConcaveImpossibleVerts.empty())
      return false;
    std::set<int> Verts = D.ConcaveImpossibleVerts;
    std::vector<EdgeType> FeaturesTetraM;
    MapFeaturesOnTetraM(D, FeaturesTetraM);
    size_t NumOldVert = D.VertPos.size();
    int Rounds = D.NMRefiner.RefineConcave(D.VertPos, D.PolyConnectivity,
                                           FeaturesTetraM, D.TetraFrameField,
                                           ConcaveTetraM, 5, &Verts);
    if (Rounds == 0) {
      std::cout << "** Fix concave joints: nothing to refine **" << std::endl;
      return false;
    }
    AfterRefine(D, P, NumOldVert, FeaturesTetraM, false);
    BuildGraph(D, P);
    CheckAndRepair(D, P);
    return true;
  }

  // ------------------------------------------------------------------------
  // FOILS
  // ------------------------------------------------------------------------

  // THE GRAPH FOR THE NEXT SET OF THE SEQUENCE (one set at a time, the
  // foils already traced fixed). G: the working graph, set to Backup and
  // modified:
  // - the FACES of the traced foils off (all their nodes);
  // - ARC TANGENCY: the nodes reached by the arcs going out of the traced
  //   nodes off (the arcs link the nodes of the same direction around an
  //   edge: a new foil cannot go on beyond a traced one or lie along it
  //   with the same direction; crossing it and T junctions stay possible);
  // - the CONCAVE FACES of the other sets off (their seeds);
  // - SURFACE EDGES ONCE (SurfaceOnce): a surface edge (not concave) used
  //   by a traced foil cannot be used again, in no direction: all the
  //   nodes of the faces on it off (Tetra: the tet mesh, for its surface);
  // - ExtraOff off (e.g. the nodes forbidden by the untangle);
  // - TExits (from the second round): the edges of the traced foils are
  //   barriers, the arcs across removed, exits there (T junctions).
  // The own concave nodes of the set (OwnChains) are never switched off
  // by the arc tangency. FoilOfNode: the task of each node (0 none);
  // ExcludeTask: a task left out (its foil traced again, 0 none)
  struct SeqModsResult {
    std::vector<int> OffNodes; // to switch off again after the seeds
    std::set<EdgeType> TJunctionEdges;
    int NumFacesOff = 0, NumArcOff = 0, NumConcaveOff = 0, NumExtraOff = 0;
    int NumSurfEdges = 0, NumSurfOff = 0;
    int NumNoNewCross = 0;
    int NumCut = 0, NumExits = 0, NumOwnEdges = 0;
    // the nodes off at the vertices with two traced foils (CornerTwoFoils)
    int NumCornerOff = 0, NumCornerVerts = 0;
    // the vertices of the traced foils: a switch line of the new foil can
    // end there (a foil ending on a traced one, T junction), as on the
    // surface and the singularities (SwitchEndVerts)
    std::vector<int> FoilVerts;
    // (debug) why each node is off: 1 face of a traced foil, 2 arc
    // tangency (linked to a traced foil), 3 two foils at a surface vertex
    // (corner created), 4 surface edge used, 5 concave of another set, 6
    // extra (untangle). See OffWhyName
    std::map<int, int> OffWhy;
  };
  static const char *OffWhyName(int Why) {
    switch (Why) {
    case 1:
      return "face of a traced foil";
    case 2:
      return "tangent to a traced foil (arc)";
    case 3:
      return "two foils at a surface vertex";
    case 4:
      return "surface edge already used";
    case 5:
      return "concave of another set";
    case 6:
      return "untangle";
    }
    return "?";
  }
  // THE NODES WITHIN Steps STEPS OF THE SEEDS (Starts), on the active arcs
  // of G (enabled nodes and arcs), inside Within if not empty. Region: true
  // on them. Returns their number
  static int NodesWithinSteps(const Geo::LabelNeighOrientedGraph<ScalarType> &G,
                              const std::vector<int> &Starts, const int Steps,
                              const std::vector<bool> &Within,
                              std::vector<bool> &Region) {
    const size_t NN = G.N.size();
    Region.assign(NN, false);
    std::vector<int> Front;
    for (int s : Starts)
      if ((s >= 0) && ((size_t)s < NN) && !Region[s]) {
        Region[s] = true;
        Front.push_back(s);
      }
    int Num = (int)Front.size();
    for (int step = 0; step < Steps && !Front.empty(); step++) {
      std::vector<int> Next;
      for (int n : Front)
        for (size_t l = 0; l < G.N[n].size(); l++)
          for (auto &A : G.N[n][l]) {
            int m = A.N;
            if (!A.Enabled || (m < 0) || ((size_t)m >= NN) || Region[m] ||
                !G.IsEnabled(m))
              continue;
            if (!Within.empty() && ((size_t)m < Within.size()) && !Within[m])
              continue;
            Region[m] = true;
            Next.push_back(m);
            Num++;
          }
      Front.swap(Next);
    }
    return Num;
  }

  // THE SAT ON A GROWING DOMAIN: the solve (Solve, given its domain) first
  // within Step0 steps of the seeds, then the double, ... until solved or
  // the domain does not grow any more (the whole Within, the last try): the
  // solutions close to the seeds first (no far connections when a compact
  // one exists). True if solved
  static bool SolveGrowingDomain(
      const Geo::LabelNeighOrientedGraph<ScalarType> &G,
      const std::vector<int> &Starts, const std::vector<bool> &Within,
      const int Step0,
      const std::function<bool(const std::vector<bool> &)> &Solve,
      // (the steps of the domain solved, or of the last one: -1 the whole)
      int *StepsUsed = nullptr) {
    int PrevNum = -1;
    for (int Steps = std::max(1, Step0);; Steps *= 2) {
      std::vector<bool> Region;
      const int Num = NodesWithinSteps(G, Starts, Steps, Within, Region);
      // (not grown: the whole domain reached, the last try)
      const bool Last = (Num == PrevNum);
      if (!Last) {
        std::cout << "** SAT domain: " << Steps << " steps, " << Num
                  << " nodes" << std::endl;
        if (StepsUsed != nullptr)
          *StepsUsed = Steps;
        if (Solve(Region))
          return true;
      }
      if (Last) {
        if (StepsUsed != nullptr)
          *StepsUsed = -1;
        return false;
      }
      PrevNum = Num;
    }
  }

  // THE SWITCH PATHS BY WHERE THEY START: from the concave chains
  // (FromConcave) and / or from the singular curves (FromSing). Returns
  // their indices in G.SwitchPaths
  static std::vector<int>
  SwitchPathsBySource(const Geo::LabelNeighOrientedGraph<ScalarType> &G,
                      const bool FromConcave, const bool FromSing) {
    std::vector<int> R;
    for (size_t p = 0; p < G.SwitchPaths.size(); p++) {
      const int L = (p < G.SwitchPathLabel.size()) ? G.SwitchPathLabel[p] : 0;
      if (((L >= 0) && FromConcave) || ((L < 0) && FromSing))
        R.push_back((int)p);
    }
    std::cout << " ** Switch paths by source: " << R.size() << " of "
              << G.SwitchPaths.size() << " ("
              << (FromConcave ? "concave" : "") << (FromConcave && FromSing ? " + " : "")
              << (FromSing ? "singular" : "") << ")" << std::endl;
    return R;
  }

  // THE SWITCH PATHS CONNECTED TO THE CONCAVE CHAINS TRACED (OwnLabels):
  // the paths from them, the singular curves they reach, the paths from
  // those curves, the curves these reach, ... (the closure); the paths of
  // other concave chains and of singular curves not reached are left out.
  // Returns their indices in G.SwitchPaths
  static std::vector<int>
  SwitchPathsReachable(const Geo::LabelNeighOrientedGraph<ScalarType> &G,
                       const std::vector<int> &OwnLabels,
                       // the levels of singular curves: 0 only the paths of
                       // the own concave chains, 1 also the paths from the
                       // curves they reach, ... (< 0: all the closure)
                       const int MaxLevels = -1) {
    const size_t NP = G.SwitchPaths.size();
    std::set<int> Own(OwnLabels.begin(), OwnLabels.end());
    std::vector<bool> In(NP, false);
    std::set<int> Reached;
    std::vector<int> Queue;
    // (the level of each curve reached)
    std::map<int, int> Level;
    int CurLevel = 1;
    auto Take = [&](size_t p) {
      if (In[p])
        return;
      In[p] = true;
      int c = (p < G.SwitchPathEndCurve.size()) ? G.SwitchPathEndCurve[p] : -1;
      if ((c >= 0) && Reached.insert(c).second) {
        Queue.push_back(c);
        Level[c] = CurLevel;
      }
    };
    for (size_t p = 0; p < NP && p < G.SwitchPathLabel.size(); p++)
      if ((G.SwitchPathLabel[p] >= 0) && (Own.count(G.SwitchPathLabel[p]) > 0))
        Take(p);
    // (breadth first: the levels in order)
    for (size_t q = 0; q < Queue.size(); q++) {
      int c = Queue[q];
      if ((MaxLevels >= 0) && (Level[c] > MaxLevels))
        continue;
      CurLevel = Level[c] + 1;
      for (size_t p = 0; p < NP && p < G.SwitchPathLabel.size(); p++)
        if (G.SwitchPathLabel[p] == -1 - c)
          Take(p);
    }
    std::vector<int> R;
    for (size_t p = 0; p < NP; p++)
      if (In[p])
        R.push_back((int)p);
    // (how many from the own chains, the curves reached)
    int NumOwn = 0, NumToSurf = 0;
    for (int p : R)
      if ((p < (int)G.SwitchPathLabel.size()) && (G.SwitchPathLabel[p] >= 0)) {
        NumOwn++;
        if ((p >= (int)G.SwitchPathEndCurve.size()) ||
            (G.SwitchPathEndCurve[p] < 0))
          NumToSurf++;
      }
    std::cout << " ** Connected switch paths: " << R.size() << " of " << NP
              << " (" << NumOwn << " from the " << Own.size()
              << " concave labels, " << NumToSurf << " of them to the "
              << "surface; " << Reached.size() << " singular curves reached, "
              << (R.size() - NumOwn) << " paths from them)" << std::endl;
    return R;
  }

  // THE SWITCH PATHS OF A SOLUTION (the precomputed ones, G.SwitchPaths):
  // the paths whose edges are all switch edges of the solution Sol (a
  // switch arc of the edge with both its nodes in the solution). Returns
  // their indices
  static std::vector<int>
  SwitchPathsOfSolution(const Geo::LabelNeighOrientedGraph<ScalarType> &G,
                        const std::vector<std::vector<int>> &Faces,
                        const std::vector<bool> &Sol) {
    auto Key = [](int a, int b) {
      return EdgeType(std::min(a, b), std::max(a, b));
    };
    std::set<EdgeType> SwE;
    for (size_t n = 0; n < G.N.size() && n < Sol.size(); n++) {
      if (!Sol[n])
        continue;
      const std::vector<int> &F =
          Faces[Field::FrameFieldM3Graph::ElemOfNode((int)n)];
      for (size_t l = 0; l < G.N[n].size(); l++)
        for (auto &A : G.N[n][l])
          if (A.Deviation && A.Enabled && (A.N >= 0) &&
              (A.N < (int)Sol.size()) && Sol[A.N])
            SwE.insert(Key(F[l], F[(l + 1) % F.size()]));
    }
    std::vector<int> Used;
    for (size_t p = 0; p < G.SwitchPaths.size(); p++) {
      bool All = !G.SwitchPaths[p].empty();
      for (auto &E : G.SwitchPaths[p])
        if (SwE.count(Key(E.first, E.second)) == 0) {
          All = false;
          break;
        }
      if (All)
        Used.push_back((int)p);
    }
    std::cout << "** Switch paths of the solution: " << Used.size() << " of "
              << G.SwitchPaths.size() << " (" << SwE.size()
              << " switch edges) **" << std::endl;
    return Used;
  }

  // THE SWITCHES OF A SET: only the switch arcs (deviation arcs) on the
  // walks from the vertices of the own concave chains (and from the
  // singular vertices, WithSing), as the switch candidates of the graph
  // (M3SheetWalks::SwitchCandidateEdges, on the full graph Backup); the
  // others disabled in G for this trace (the sequence builds G again from
  // Backup each time). OwnChains: the labels of the concave nodes; ConcaveE:
  // the concave edges. Returns the number of switch arcs disabled
  static int RestrictSwitchesToSet(
      Geo::LabelNeighOrientedGraph<ScalarType> &G,
      const Geo::LabelNeighOrientedGraph<ScalarType> &Backup, const Data &D,
      const std::vector<int> &OwnChains, const std::set<EdgeType> &ConcaveE,
      const bool WithSing, const bool SideEdgesOnly) {
    auto Key = [](int a, int b) {
      return EdgeType(std::min(a, b), std::max(a, b));
    };
    // the vertices of the own concave chains (the concave edges of the
    // faces of their concave nodes)
    std::set<int> Own(OwnChains.begin(), OwnChains.end());
    std::set<int> Starts;
    for (size_t i = 0; i < Backup.NodesOnConcaveE.size(); i++) {
      if ((i >= Backup.NodesOnConcaveELabel.size()) ||
          (Own.count(Backup.NodesOnConcaveELabel[i]) == 0))
        continue;
      const std::vector<int> &F =
          D.TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode(
              Backup.NodesOnConcaveE[i])];
      for (size_t j = 0; j < F.size(); j++) {
        EdgeType K = Key(F[j], F[(j + 1) % F.size()]);
        if (ConcaveE.count(K) > 0) {
          Starts.insert(K.first);
          Starts.insert(K.second);
        }
      }
    }
    if (WithSing)
      Starts.insert(D.SingularVerts.begin(), D.SingularVerts.end());
    if (Starts.empty())
      return 0;
    // the candidate edges of the walks from them (on the full graph)
    std::set<EdgeType> CandE;
    Geo::M3SheetWalks<ScalarType, FrameType> Walks(
        Backup, D.VertPos, D.TetraInternalFaces, D.InternalFacesFrameField);
    Walks.SwitchCandidateEdges(Starts, CandE, SideEdgesOnly);
    // the switch arcs off the candidates disabled (the edge of the arc: the
    // label of the arc in the face of its node)
    int NumOff = 0;
    for (size_t n = 0; n < G.N.size(); n++) {
      const std::vector<int> &F =
          D.TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode((int)n)];
      for (size_t l = 0; l < G.N[n].size(); l++)
        for (auto &A : G.N[n][l]) {
          if (!A.Deviation || !A.Enabled)
            continue;
          if (CandE.count(Key(F[l], F[(l + 1) % F.size()])) > 0)
            continue;
          A.Enabled = false;
          NumOff++;
        }
    }
    return NumOff;
  }

  static SeqModsResult ApplySequenceMods(
      Geo::LabelNeighOrientedGraph<ScalarType> &G,
      const Geo::LabelNeighOrientedGraph<ScalarType> &Backup,
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::vector<int> &FoilOfNode, const int ExcludeTask,
      const bool TExits, const std::vector<int> *OwnChains,
      const bool ReserveConcave, const bool ArcTangent,
      const std::set<EdgeType> &ConcaveE, const std::set<int> *ExtraOff,
      const std::vector<std::vector<int>> *Tetra = nullptr,
      const bool SurfaceOnce = true,
      // at most two foils through a vertex: the faces through a vertex of
      // two traced foils off (their own concave nodes kept)
      const bool CornerTwoFoils = false,
      // (debug) the nodes off for this reason (OffWhy) left on: which rule
      // blocks a set (0: none skipped)
      const int SkipWhy = 0) {
    SeqModsResult R;
    G = Backup;
    // the faces / edges of the traced foils (not the excluded one)
    std::set<int> AccumF;
    std::set<EdgeType> AccumE;
    std::vector<int> TracedN;
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      if ((FoilOfNode[n] <= 0) || (FoilOfNode[n] == ExcludeTask))
        continue;
      TracedN.push_back((int)n);
      int f = Field::FrameFieldM3Graph::ElemOfNode((int)n);
      AccumF.insert(f);
      const std::vector<int> &F = TetraInternalFaces[f];
      for (size_t j = 0; j < F.size(); j++)
        AccumE.insert(SortedE(F[j], F[(j + 1) % F.size()]));
    }
    std::set<int> Off;
    for (int f : AccumF)
      for (int dd = 0; dd < 3; dd++)
        Off.insert(Field::FrameFieldM3Graph::NodeOfElemDir(f, dd));
    R.NumFacesOff = (int)AccumF.size();
    // (debug) the reason of the nodes off since the last call
    auto Tag = [&](int Why) {
      for (int n : Off)
        if (R.OffWhy.count(n) == 0)
          R.OffWhy[n] = Why;
    };
    Tag(1);
    // the vertices of the traced foils (ends of the switch lines)
    {
      std::set<int> V;
      for (const EdgeType &E : AccumE) {
        V.insert(E.first);
        V.insert(E.second);
      }
      R.FoilVerts.assign(V.begin(), V.end());
    }
    // the own concave nodes (never off by the arc tangency)
    std::set<int> OwnNodes;
    if (OwnChains != nullptr) {
      std::set<int> Own(OwnChains->begin(), OwnChains->end());
      for (size_t i = 0; i < Backup.NodesOnConcaveE.size(); i++)
        if ((i < Backup.NodesOnConcaveELabel.size()) &&
            (Own.count(Backup.NodesOnConcaveELabel[i]) > 0))
          OwnNodes.insert(Backup.NodesOnConcaveE[i]);
      // THE FAN OF THE OWN CONCAVE EDGES: every node (any direction) of the
      // faces through a concave edge of the set. The other side of the same
      // concave feature (another chain, traced before) has its foil there
      // too: the two foils meet along the edge, so they are linked by arcs
      // there; with the tangency (and the cover in the other directions)
      // the faces of the set were all off and nothing could be traced
      std::set<int> OwnFaces;
      for (int n : OwnNodes)
        OwnFaces.insert(Field::FrameFieldM3Graph::ElemOfNode(n));
      std::set<EdgeType> OwnE;
      for (int f : OwnFaces) {
        const std::vector<int> &F = TetraInternalFaces[f];
        for (size_t j = 0; j < F.size(); j++) {
          EdgeType E = SortedE(F[j], F[(j + 1) % F.size()]);
          if (ConcaveE.count(E) > 0)
            OwnE.insert(E);
        }
      }
      if (!OwnE.empty())
        for (size_t f = 0; f < TetraInternalFaces.size(); f++) {
          const std::vector<int> &F = TetraInternalFaces[f];
          bool On = false;
          for (size_t j = 0; (j < F.size()) && !On; j++)
            On = (OwnE.count(SortedE(F[j], F[(j + 1) % F.size()])) > 0);
          if (!On)
            continue;
          for (int dd = 0; dd < 3; dd++)
            OwnNodes.insert(
                Field::FrameFieldM3Graph::NodeOfElemDir((int)f, dd));
        }
    }
    // ARC TANGENCY: the nodes linked to the traced ones (out going arcs)
    if (ArcTangent)
      for (int n : TracedN)
        for (size_t l = 0; l < Backup.N[n].size(); l++)
          for (size_t k = 0; k < Backup.N[n][l].size(); k++) {
            // (not the M3 switch arcs: they link different directions, the
            // nodes there are not tangent)
            if (Backup.N[n][l][k].Deviation)
              continue;
            int m = Backup.N[n][l][k].N;
            if ((m < 0) || (OwnNodes.count(m) > 0) ||
                (AccumF.count(Field::FrameFieldM3Graph::ElemOfNode(m)) > 0))
              continue;
            if (Off.insert(m).second)
              R.NumArcOff++;
          }
    Tag(2);
    // TWO FOILS AT MOST THROUGH A VERTEX: the vertices of two (or more)
    // traced foils (a corner formed: crossing, T junction), every node of
    // every face through them off for the next foils
    if (CornerTwoFoils) {
      std::map<int, std::set<int>> VertFoils;
      for (int n : TracedN) {
        const std::vector<int> &F =
            TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode(n)];
        for (int v : F)
          VertFoils[v].insert(FoilOfNode[n]);
      }
      // std::set<int> CornerV;
      // for (auto &VF : VertFoils)
      //   if (VF.second.size() >= 2)
      //     CornerV.insert(VF.first);
      // (the CORNERS CREATED: the vertices of two traced foils ON THE
      // SURFACE, two foils and the surface meeting at a point as at a corner
      // of the mesh; not the whole lines where two foils meet inside)
      std::set<int> SurfV;
      if (Tetra != nullptr) {
        std::map<std::array<int, 3>, int> FC;
        for (auto &T : *Tetra)
          for (int f = 0; f < 4; f++) {
            std::array<int, 3> K;
            int j = 0;
            for (int i = 0; i < 4; i++)
              if (i != f)
                K[j++] = T[i];
            std::sort(K.begin(), K.end());
            FC[K]++;
          }
        for (auto &F : FC)
          if (F.second == 1)
            SurfV.insert(F.first.begin(), F.first.end());
      }
      // std::set<int> CornerV;
      // for (auto &VF : VertFoils)
      //   if ((VF.second.size() >= 2) && (SurfV.count(VF.first) > 0))
      //     CornerV.insert(VF.first);
      // (not the vertices on the concave features, as the corners of the
      // mesh in DisableCornerFaces: where concave chains meet each chain
      // needs its own foil through the vertex, blocking it after two foils
      // left the other chains without one)
      std::set<int> ConcV;
      for (const EdgeType &E : ConcaveE) {
        ConcV.insert(E.first);
        ConcV.insert(E.second);
      }
      std::set<int> CornerV;
      for (auto &VF : VertFoils)
        if ((VF.second.size() >= 2) && (SurfV.count(VF.first) > 0) &&
            (ConcV.count(VF.first) == 0))
          CornerV.insert(VF.first);
      R.NumCornerVerts = (int)CornerV.size();
      if (!CornerV.empty())
        for (size_t f = 0; f < TetraInternalFaces.size(); f++) {
          bool Has = false;
          for (int v : TetraInternalFaces[f])
            Has = Has || (CornerV.count(v) > 0);
          if (!Has || (AccumF.count((int)f) > 0))
            continue;
          for (int dd = 0; dd < 3; dd++) {
            int m = Field::FrameFieldM3Graph::NodeOfElemDir((int)f, dd);
            if (OwnNodes.count(m) > 0)
              continue;
            if (Off.insert(m).second)
              R.NumCornerOff++;
          }
        }
    }
    Tag(3);
    // SURFACE EDGES ONCE: the surface edges (faces of one tetra only) of
    // the traced foils, not concave: every node of every face on them off
    if (SurfaceOnce && (Tetra != nullptr)) {
      std::map<std::array<int, 3>, int> FaceCount;
      for (auto &T : *Tetra)
        for (int f = 0; f < 4; f++) {
          std::array<int, 3> K;
          int j = 0;
          for (int i = 0; i < 4; i++)
            if (i != f)
              K[j++] = T[i];
          std::sort(K.begin(), K.end());
          FaceCount[K]++;
        }
      std::set<EdgeType> SurfE;
      for (auto &FC : FaceCount)
        if (FC.second == 1)
          for (int i = 0; i < 3; i++)
            SurfE.insert(SortedE(FC.first[i], FC.first[(i + 1) % 3]));
      std::set<EdgeType> Used;
      for (auto &E : AccumE)
        if ((SurfE.count(E) > 0) && (ConcaveE.count(E) == 0))
          Used.insert(E);
      R.NumSurfEdges = (int)Used.size();
      if (!Used.empty())
        for (size_t f = 0; f < TetraInternalFaces.size(); f++) {
          if (AccumF.count((int)f) > 0)
            continue;
          const std::vector<int> &F = TetraInternalFaces[f];
          bool On = false;
          for (size_t j = 0; (j < F.size()) && !On; j++)
            On = (Used.count(SortedE(F[j], F[(j + 1) % F.size()])) > 0);
          if (!On)
            continue;
          for (int dd = 0; dd < 3; dd++)
            if (Off.insert(Field::FrameFieldM3Graph::NodeOfElemDir((int)f, dd))
                    .second)
              R.NumSurfOff++;
        }
    }
    Tag(4);
    // the concave faces of the other sets
    if (ReserveConcave && (OwnChains != nullptr)) {
      std::set<int> Chains(OwnChains->begin(), OwnChains->end());
      size_t B = Off.size();
      R.NumConcaveOff = FoilUntangle<ScalarType>::OtherConcaveFacesNodes(
          Backup, TetraInternalFaces, Chains, std::set<EdgeType>(), ConcaveE,
          Off);
      // and all the faces through a concave edge of another set (not only
      // its concave nodes): a set never touches the concave edges of the
      // others
      R.NumConcaveOff += FoilUntangle<ScalarType>::OtherConcaveEdgeFacesNodes(
          Backup, TetraInternalFaces, Chains, ConcaveE, Off);
      (void)B;
    }
    Tag(5);
    if (ExtraOff != nullptr) {
      size_t B = Off.size();
      Off.insert(ExtraOff->begin(), ExtraOff->end());
      R.NumExtraOff = (int)(Off.size() - B);
    }
    Tag(6);
    if (SkipWhy > 0)
      for (auto It = Off.begin(); It != Off.end();) {
        auto W = R.OffWhy.find(*It);
        if ((W != R.OffWhy.end()) && (W->second == SkipWhy))
          It = Off.erase(It);
        else
          ++It;
      }
    for (int n : Off) {
      R.OffNodes.push_back(n);
      G.DisableNode(n);
    }
    // the edges of the excluded foil are not barriers (the foils traced
    // after it that end on it have their border on its edges)
    if (ExcludeTask > 0)
      for (size_t n = 0; n < FoilOfNode.size(); n++) {
        if (FoilOfNode[n] != ExcludeTask)
          continue;
        const std::vector<int> &F =
            TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode((int)n)];
        for (size_t j = 0; j < F.size(); j++)
          R.NumOwnEdges +=
              (int)AccumE.erase(SortedE(F[j], F[(j + 1) % F.size()]));
      }
    // NO NEW CROSSINGS (a foil traced again: ExcludeTask): the arcs across
    // the edges of the other foils removed (no exit), but on the edges of
    // the old foil (the crossings it already had): the fixed foils are not
    // variables, the no crossing constraint does not see them
    if ((ExcludeTask > 0) && !TExits) {
      std::set<EdgeType> OwnE;
      for (size_t n = 0; n < FoilOfNode.size(); n++) {
        if (FoilOfNode[n] != ExcludeTask)
          continue;
        const std::vector<int> &F =
            TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode((int)n)];
        for (size_t j = 0; j < F.size(); j++)
          OwnE.insert(SortedE(F[j], F[(j + 1) % F.size()]));
      }
      for (size_t n = 0; n < G.NumNodes(); n++) {
        int f = Field::FrameFieldM3Graph::ElemOfNode((int)n);
        if (AccumF.count(f) > 0)
          continue;
        const std::vector<int> &F = TetraInternalFaces[f];
        for (int l = 0; l < (int)F.size(); l++) {
          EdgeType E = SortedE(F[l], F[(l + 1) % F.size()]);
          if ((AccumE.count(E) == 0) || (OwnE.count(E) > 0) ||
              (ConcaveE.count(E) > 0))
            continue;
          G.ClearNeighbor((int)n, l);
          R.NumNoNewCross++;
        }
      }
    }
    // BARRIERS (T junctions): the arcs across the edges of the foils
    // removed, exits there
    if (TExits) {
      for (size_t n = 0; n < G.NumNodes(); n++) {
        int f = Field::FrameFieldM3Graph::ElemOfNode((int)n);
        if (AccumF.count(f) > 0)
          continue;
        const std::vector<int> &F = TetraInternalFaces[f];
        for (int l = 0; l < (int)F.size(); l++) {
          if (AccumE.count(SortedE(F[l], F[(l + 1) % F.size()])) == 0)
            continue;
          G.ClearNeighbor((int)n, l);
          R.NumCut++;
          G.SetExit((int)n, l);
          R.NumExits++;
        }
      }
      R.TJunctionEdges = AccumE;
    }
    return R;
  }

  // (replaced by PrepareM3GraphForTracing::ReachedFromSeeds, in the
  // library)
  // // THE REACHABLE PART OF THE GRAPH: the enabled nodes reached from Starts
  // // (the seeds, the cover candidates) by the enabled arcs; the deviation
  // // arcs (M3 switches) only with UseSwitches. The rest cannot be in a foil
  // // from those seeds: not variables. Reach: per node. Returns the number
  // static int ReachableNodes(const Geo::LabelNeighOrientedGraph<ScalarType> &G,
  //                           const std::vector<int> &Starts,
  //                           const bool UseSwitches, std::vector<bool> &Reach) {
  //   Reach.assign(G.NumNodes(), false);
  //   std::vector<int> Stack;
  //   for (int n : Starts)
  //     if ((n >= 0) && (n < (int)Reach.size()) && G.IsEnabled(n) && !Reach[n]) {
  //       Reach[n] = true;
  //       Stack.push_back(n);
  //     }
  //   int Num = (int)Stack.size();
  //   while (!Stack.empty()) {
  //     int n = Stack.back();
  //     Stack.pop_back();
  //     for (size_t l = 0; l < G.N[n].size(); l++)
  //       for (size_t k = 0; k < G.N[n][l].size(); k++) {
  //         const auto &A = G.N[n][l][k];
  //         if (!A.Enabled || (A.Deviation && !UseSwitches))
  //           continue;
  //         int m = A.N;
  //         if ((m < 0) || (m >= (int)Reach.size()) || Reach[m] ||
  //             !G.IsEnabled(m))
  //           continue;
  //         Reach[m] = true;
  //         Num++;
  //         Stack.push_back(m);
  //       }
  //   }
  //   return Num;
  // }

  // TRACE A SET WITH FALLBACK: Trace(Strict) traces the set with the strict
  // rules of the sequence (the arc tangency: no tangent contact with the
  // traced foils) or without them. First strict; if it fails (not enough
  // freedom there) again without them: the set is traced anyway, its
  // tangent contacts left to the untangle. Returns true if traced
  // GREEDY MINIMIZATION OF A SOLUTION (SheetIterativeOptimizerM3): each
  // sheet of Sol a foil, its vertices pushed off their stars while the
  // energy decreases (valid moves only, the concave edges and the Hard nodes
  // kept, the rest of the border moves). Sol updated. Returns the moves done
  static int GreedyMinimizeSolution(Data &D, const InitParam &P,
                                    std::vector<bool> &Sol,
                                    const std::vector<int> &Hard,
                                    const std::vector<std::vector<int>>
                                        *CoverGroups = nullptr) {
    typedef SheetIterativeOptimizerM3<ScalarType> SIO;
    typename SIO::MeshRefs M{D.TetraInternalFaces, D.VertPos,
                             D.InternalFacesFrameField, D.Graph,
                             D.PolyConnectivity};
    // the concave edges (the only fixed borders)
    std::vector<EdgeType> CT;
    MapConcaveFeaturesOnTetraM(D, CT);
    std::set<EdgeType> ConcaveE;
    for (auto &E : CT)
      ConcaveE.insert(SortedE(E.first, E.second));
    return SIO::Optimize(Sol, M, Hard, P.GreedyAlignWeight, &ConcaveE,
                         CoverGroups);
  }

  // GREEDY DIAGNOSTIC on a good solution (SheetIterativeOptimizerM3::
  // Diagnose): bug or locality of the greedy
  static void GreedyDiagnose(Data &D, const InitParam &P,
                             const std::vector<bool> &Sol,
                             const std::vector<int> &Hard,
                             const std::vector<std::vector<int>> *CoverGroups) {
    typedef SheetIterativeOptimizerM3<ScalarType> SIO;
    typename SIO::MeshRefs M{D.TetraInternalFaces, D.VertPos,
                             D.InternalFacesFrameField, D.Graph,
                             D.PolyConnectivity};
    std::vector<EdgeType> CT;
    MapConcaveFeaturesOnTetraM(D, CT);
    std::set<EdgeType> ConcaveE;
    for (auto &E : CT)
      ConcaveE.insert(SortedE(E.first, E.second));
    SIO::Diagnose(Sol, M, Hard, P.GreedyAlignWeight, &ConcaveE, CoverGroups);
  }

  // THE ENERGY of a solution as the ILP has it (SheetIterativeOptimizerM3::
  // Energy): to compare the solvers on the same set
  static ScalarType SolutionEnergy(const Data &D, const InitParam &P,
                                   const std::vector<bool> &Sol) {
    return SheetIterativeOptimizerM3<ScalarType>::Energy(D.Graph, Sol,
                                                         P.GreedyAlignWeight);
  }

  // THE SOLVER of the traces (InitParam::Solver)
  static bool SolverUsesSAT(const InitParam &P) {
    return P.Solver != InitParam::SolverILP;
  }
  static bool SolverUsesGreedy(const InitParam &P) {
    return (P.Solver == InitParam::SolverSATGreedy) ||
           (P.Solver == InitParam::SolverSATGreedyILP);
  }
  static bool SolverUsesILP(const InitParam &P) {
    return P.Solver >= InitParam::SolverSATILP;
  }
  // the name of the solver ("SAT + Greedy + ILP")
  static std::string SolverName(const InitParam &P) {
    static const char *Names[] = {"SAT", "SAT + Greedy", "SAT + ILP",
                                  "SAT + Greedy + ILP", "ILP"};
    return ((P.Solver >= 0) && (P.Solver <= 4)) ? Names[P.Solver] : "?";
  }
  // the ILP started from a SAT solution (the band around it)
  static bool SolverILPFromSAT(const InitParam &P) {
    return SolverUsesILP(P) && SolverUsesSAT(P);
  }

  // the solvers of the application used by SolveWithMode: SAT and ILP
  // (their solution in Sol, true if solved; the ILP from its start when
  // SolverILPFromSAT), StoreStart (Sol the start of the ILP), Extract (the
  // foil surfaces from Sol)
  struct SolveFns {
    std::function<bool()> SAT;
    std::function<bool()> ILP;
    std::function<void()> StoreStart;
    std::function<void()> Extract;
    // the ILP has soft constraints (it may solve what the SAT cannot): tried
    // also when the SAT is UNSAT; false: the same hard constraints, an
    // UNSAT SAT is the answer (no ILP)
    bool ILPRelaxed = false;
    // this solve with the M3 switches, and the ILP from scratch (no SAT
    // start) for it (InitParam::SwitchesILPFromScratch)
    bool Switches = false;
    std::function<bool()> ILPScratch;
    // (a note on the last SAT for the log, e.g. its domain: "16 steps")
    std::function<std::string()> SATNote;
  };

  // (old SolveWithMode: without the times)
  // // ONE SOLVE with the solver of P: SAT, SAT + Greedy (the greedy moves on
  // // the SAT solution), SAT + ILP (the ILP runs its SAT start), SAT + Greedy
  // // + ILP (the greedy solution the start of the ILP), ILP. True if solved
  // static bool SolveWithMode(Data &D, const InitParam &P,
  //                           std::vector<bool> &Sol,
  //                           const std::vector<int> &Hard,
  //                           const std::vector<std::vector<int>> *CoverGroups,
  //                           const SolveFns &F) {
  //   // the ILP alone (from scratch or from its SAT start)
  //   if (SolverUsesILP(P) && !SolverUsesGreedy(P))
  //     return F.ILP();
  //   const bool Solved = F.SAT();
  //   if (!Solved || !SolverUsesGreedy(P))
  //     return Solved;
  //   // (the concave edge sides: covered, not locked)
  //   GreedyMinimizeSolution(D, P, Sol, Hard, CoverGroups);
  //   if (SolverUsesILP(P)) {
  //     F.StoreStart();
  //     return F.ILP();
  //   }
  //   F.Extract();
  //   return true;
  // }

  // THE TIMES of the phases of the traces (SolveWithMode, the refinement
  // around the foils): seconds and number of runs of each phase, summed
  struct TraceTimes {
    enum Phase { SAT = 0, Greedy = 1, ILP = 2, Refine = 3, NumPhases = 4 };
    double Time[NumPhases] = {0, 0, 0, 0};
    int Count[NumPhases] = {0, 0, 0, 0};
    void Clear() { *this = TraceTimes(); }
    void Add(const Phase Ph, const double T) {
      Time[Ph] += T;
      Count[Ph]++;
    }
    void Add(const TraceTimes &O) {
      for (int i = 0; i < NumPhases; i++) {
        Time[i] += O.Time[i];
        Count[i] += O.Count[i];
      }
    }
    double Total() const {
      double Sum = 0;
      for (int i = 0; i < NumPhases; i++)
        Sum += Time[i];
      return Sum;
    }
    // "SAT 0.31 s, ILP 0.75 s" (the phases run only; with the number of
    // runs when more than one)
    std::string Text() const {
      static const char *Names[NumPhases] = {"SAT", "Greedy", "ILP",
                                             "Refine"};
      std::ostringstream Out;
      Out.setf(std::ios::fixed);
      Out.precision(2);
      bool First = true;
      for (int i = 0; i < NumPhases; i++) {
        if (Count[i] == 0)
          continue;
        Out << (First ? "" : ", ") << Names[i] << " " << Time[i] << " s";
        if (Count[i] > 1)
          Out << " (" << Count[i] << ")";
        First = false;
      }
      return First ? std::string("-") : Out.str();
    }
  };

  // QUIET OUTPUT: while an object lives (nested: the outer one only),
  // everything written to the standard output (std::cout, printf, Gurobi,
  // the kissat processes) is dropped; Report writes anyway. Quiet false:
  // nothing changes
  struct QuietOutput {
    static int &Depth() {
      static int D = 0;
      return D;
    }
    // the standard output saved (-1: not quiet)
    static int &SavedOut() {
      static int F = -1;
      return F;
    }
    const bool Active;
    explicit QuietOutput(const bool Quiet) : Active(Quiet) {
      if (!Active)
        return;
      if (Depth()++ > 0)
        return;
      std::cout.flush();
      fflush(stdout);
      const int Null = open("/dev/null", O_WRONLY);
      if (Null < 0)
        return;
      SavedOut() = dup(STDOUT_FILENO);
      dup2(Null, STDOUT_FILENO);
      close(Null);
    }
    ~QuietOutput() {
      if (!Active)
        return;
      if (--Depth() > 0)
        return;
      std::cout.flush();
      fflush(stdout);
      if (SavedOut() >= 0) {
        dup2(SavedOut(), STDOUT_FILENO);
        close(SavedOut());
        SavedOut() = -1;
      }
    }
  };

  // a line always shown (also inside a QuietOutput)
  static void Report(const std::string &Line) {
    if (QuietOutput::SavedOut() < 0) {
      std::cout << Line << std::endl;
      return;
    }
    const std::string Msg = Line + "\n";
    ssize_t W = write(QuietOutput::SavedOut(), Msg.c_str(), Msg.size());
    (void)W;
  }

  // (old SolveWithMode: without the steps)
  // // ONE SOLVE with the solver of P: SAT, SAT + Greedy (the greedy moves on
  // // the SAT solution), SAT + ILP (the SAT solution the start of the ILP),
  // // SAT + Greedy + ILP (the greedy solution the start of the ILP), ILP.
  // // True if solved. The times of the phases added to Times
  // static bool SolveWithMode(Data &D, const InitParam &P,
  //                           std::vector<bool> &Sol,
  //                           const std::vector<int> &Hard,
  //                           const std::vector<std::vector<int>> *CoverGroups,
  //                           const SolveFns &F,
  //                           TraceTimes *Times = nullptr) {
  //   typedef std::chrono::steady_clock Clock;
  //   // a phase timed
  //   auto Timed = [&](const typename TraceTimes::Phase Ph, auto &&Fn) {
  //     auto t0 = Clock::now();
  //     auto R = Fn();
  //     if (Times)
  //       Times->Add(Ph, std::chrono::duration<double>(Clock::now() - t0)
  //                          .count());
  //     return R;
  //   };
  //   // the ILP alone (from scratch or from its SAT start)
  //   // if (SolverUsesILP(P) && !SolverUsesGreedy(P))
  //   //   return F.ILP();
  //   // (the ILP from scratch; with the SAT start the SAT run here, to time
  //   // the two phases: the driver finds it stored for these seeds)
  //   if (!SolverUsesSAT(P))
  //     return Timed(TraceTimes::ILP, F.ILP);
  //   const bool Solved = Timed(TraceTimes::SAT, F.SAT);
  //   // (SAT not solved: the ILP anyway, from the seeds, as before)
  //   if (!Solved)
  //     return SolverUsesILP(P) ? Timed(TraceTimes::ILP, F.ILP) : false;
  //   if (SolverUsesGreedy(P)) {
  //     // (the concave edge sides: covered, not locked)
  //     Timed(TraceTimes::Greedy, [&]() {
  //       return GreedyMinimizeSolution(D, P, Sol, Hard, CoverGroups);
  //     });
  //     if (!SolverUsesILP(P))
  //       F.Extract();
  //   }
  //   if (!SolverUsesILP(P))
  //     return true;
  //   F.StoreStart();
  //   return Timed(TraceTimes::ILP, F.ILP);
  // }

  // ONE SOLVE with the solver of P: SAT, SAT + Greedy (the greedy moves on
  // the SAT solution), SAT + ILP (the SAT solution the start of the ILP),
  // SAT + Greedy + ILP (the greedy solution the start of the ILP), ILP.
  // True if solved. The times of the phases added to Times; Steps: what was
  // done ("SAT sat 0.40 s, ILP solved 0.72 s")
  static bool SolveWithMode(Data &D, const InitParam &P,
                            std::vector<bool> &Sol,
                            const std::vector<int> &Hard,
                            const std::vector<std::vector<int>> *CoverGroups,
                            const SolveFns &F, TraceTimes *Times = nullptr,
                            std::string *Steps = nullptr) {
    typedef std::chrono::steady_clock Clock;
    static const char *Names[] = {"SAT", "Greedy", "ILP", "Refine"};
    // a phase timed, its result written in Steps
    auto Step = [&](const typename TraceTimes::Phase Ph, const double T,
                    const std::string &Res) {
      if (Times)
        Times->Add(Ph, T);
      if (!Steps)
        return;
      char Buf[96];
      snprintf(Buf, sizeof(Buf), "%s%s %s %.2f s",
               Steps->empty() ? "" : ", ", Names[Ph], Res.c_str(), T);
      *Steps += Buf;
    };
    auto Since = [](const typename Clock::time_point &t0) {
      return std::chrono::duration<double>(Clock::now() - t0).count();
    };
    auto RunSAT = [&]() {
      auto t0 = Clock::now();
      const bool R = F.SAT();
      // Step(TraceTimes::SAT, Since(t0), R ? "sat" : "unsat");
      std::string Res = R ? "sat" : "unsat";
      if (F.SATNote) {
        const std::string N = F.SATNote();
        if (!N.empty())
          Res += " [" + N + "]";
      }
      Step(TraceTimes::SAT, Since(t0), Res);
      return R;
    };
    auto RunILP = [&]() {
      auto t0 = Clock::now();
      const bool R = F.ILP();
      Step(TraceTimes::ILP, Since(t0), R ? "solved" : "not solved");
      return R;
    };
    // the ILP from scratch; with the SAT start the SAT run here, to time
    // the two phases: the driver finds it stored for these seeds
    if (!SolverUsesSAT(P))
      return RunILP();
    // WITH THE M3 SWITCHES the ILP from scratch, no SAT start (nor greedy):
    // the band around a SAT solution with switches keeps its topology. The
    // SAT is never run with the switches (also with the SAT only solvers)
    // if (F.Switches && P.SwitchesILPFromScratch && SolverUsesILP(P) &&
    //     F.ILPScratch) {
    // (always, whatever the solver: the SAT never runs with the switches)
    // (with the precomputed switch paths, P.SwitchesSATCheck, and a solver
    // without the ILP, SAT or SAT + Greedy: the SAT is the solve, as without
    // switches; below)
    // if (F.Switches && F.ILPScratch) {
    if (F.Switches && F.ILPScratch &&
        !(P.SwitchesSATCheck && !SolverUsesILP(P))) {
      // (the SAT as a check first: UNSAT, not solved without the ILP)
      if (P.SwitchesSATCheck && !RunSAT())
        return false;
      auto t0 = Clock::now();
      const bool R = F.ILPScratch();
      Step(TraceTimes::ILP, Since(t0),
           // R ? "(from scratch) solved" : "(from scratch) not solved");
           // (the whole graph: from scratch, or from the SAT start when the
           // SAT check ran)
           R ? "(whole graph) solved" : "(whole graph) not solved");
      return R;
    }
    if (!RunSAT()) {
      // (SAT not solved: the ILP only with soft constraints, from the
      // seeds; otherwise it is infeasible as well)
      // return SolverUsesILP(P) ? Timed(TraceTimes::ILP, F.ILP) : false;
      return (SolverUsesILP(P) && F.ILPRelaxed) ? RunILP() : false;
    }
    if (SolverUsesGreedy(P)) {
      // (the concave edge sides: covered, not locked)
      auto t0 = Clock::now();
      const int Moves = GreedyMinimizeSolution(D, P, Sol, Hard, CoverGroups);
      Step(TraceTimes::Greedy, Since(t0),
           std::to_string(Moves) + " moves");
      if (!SolverUsesILP(P))
        F.Extract();
    }
    if (!SolverUsesILP(P))
      return true;
    F.StoreStart();
    return RunILP();
  }

  static bool TraceWithFallback(const std::function<bool(bool)> &Trace,
                                const bool Strict) {
    if (!Strict)
      return Trace(false);
    // if (Trace(true))
    //   return true;
    // std::cout << "*** Sequence: not traced with the arc tangency, traced "
    //              "again without it (contacts left to the untangle)"
    //           << std::endl;
    // Report("  ! not traced with No Internal Tangent: traced again without "
    //        "it (tangent contacts left to the untangle)");
    // return Trace(false);
    // NO TANGENT FOILS, ever: with the arc tangency only, a set that cannot
    // be traced with it is not traced (postponed / failed by the sequence)
    return Trace(true);
  }

  // FOIL PIECES (FoilPieces): the foils split in distinct meshes, cut along
  // the concave edges and the regular crossings, sharing their vertices
  // there; saved as Base_foil_pieces.obj / .smesh (the PLC to build the tet
  // mesh again constrained to them). FoilOfNode: the foil of each M3 node
  static bool SaveFoilPieces(const Data &D, const std::vector<int> &FoilOfNode,
                             const std::string &Base) {
    if (FoilOfNode.empty() || D.TetraInternalFaces.empty())
      return false;
    std::vector<EdgeType> CT;
    MapConcaveFeaturesOnTetraM(D, CT);
    std::set<EdgeType> ConcaveE;
    for (auto &E : CT)
      ConcaveE.insert(SortedE(E.first, E.second));
    typename FoilPieces<ScalarType>::Result R;
    FoilPieces<ScalarType>::Build(D.TetraInternalFaces,
                                  D.InternalFacesFrameField, FoilOfNode,
                                  ConcaveE, D.PolyConnectivity, R);
    return FoilPieces<ScalarType>::Save(Base, R, D.VertPos);
  }

  // RUN THE SEQUENCE: Step (the next set of the sequence, given by the
  // caller) until it returns false (nothing left in the queue) or MaxSteps
  // steps. Returns the number of steps
  static int RunSequence(const std::function<bool()> &Step,
                         const int MaxSteps = 1000) {
    int Num = 0;
    while (Num < MaxSteps) {
      Num++;
      if (!Step())
        break;
    }
    std::cout << "*** Sequence: " << Num << " steps" << std::endl;
    return Num;
  }

  // (moved to FoilUntangle::RefineAndUntangle, see UntangleFoilsRefine)
  // // REFINE AT THE CONTACTS of the foils and rebuild: the contact vertices of
  // // the foils (FoilUntangle), their stars refined (RefineAroundVerts), the
  // // graph built again (and checked / repaired if it was), then everything
  // // that refers to the old graph found again BY POSITION (the new vertices
  // // are on the old edges, the old vertex indices are kept):
  // // - FoilOfNode: the task of each M3 node (the foils);
  // // - ChainLists: lists of concave chain labels (the tasks), the new labels;
  // // - EdgeSets: sets of edges of the tet mesh (pieces of the tasks, the
  // //   switches), the new edges.
  // // Returns the number of split edges (0: nothing to do, nothing changed)
  // static int RefineContactsAndRebuild(
  //     Data &D, const InitParam &P, std::vector<int> &FoilOfNode,
  //     const std::vector<std::vector<int>> &TaskChains,
  //     const typename FoilUntangle<ScalarType>::Param &UP,
  //     std::vector<std::vector<int> *> &ChainLists,
  //     std::vector<std::set<EdgeType> *> &EdgeSets) {
  //   typedef FoilUntangle<ScalarType> FU;
  //   // the concave edges of the tet mesh (old)
  //   std::set<EdgeType> ConcaveE;
  //   {
  //     std::vector<EdgeType> CT;
  //     MapConcaveFeaturesOnTetraM(D, CT);
  //     for (auto &E : CT)
  //       ConcaveE.insert(SortedE(E.first, E.second));
  //   }
  //   // the contacts (both rules)
  //   typename FU::Param CP = UP;
  //   CP.ForceManifold = true;
  //   CP.ReserveConcave = true;
  //   std::set<int> ContactV;
  //   FU::AllContactVertices(FoilOfNode, TaskChains, D.TetraInternalFaces,
  //                          D.InternalFacesFrameField, D.Graph, ConcaveE, CP,
  //                          ContactV);
  //   std::cout << "** Refine at the contacts: " << ContactV.size()
  //             << " contact vertices" << std::endl;
  //   if (ContactV.empty())
  //     return 0;
  //   // what refers to the old graph, by position
  //   typename FU::Captured OldFoils, OldConcave;
  //   FU::CaptureFoils(FoilOfNode, D.TetraInternalFaces, D.VertPos,
  //                    D.InternalFacesFrameField, OldFoils);
  //   FU::CaptureConcave(D.Graph, D.TetraInternalFaces, D.VertPos, ConcaveE,
  //                      OldConcave);
  //   const bool WasChecked = D.HasCheckedGraph;
  //   // the refinement and the new graph
  //   int NumSplit = RefineAroundVerts(D, P, ContactV);
  //   if (NumSplit == 0)
  //     return 0;
  //   BuildGraph(D, P);
  //   if (WasChecked)
  //     CheckAndRepair(D, P);
  //   // the new concave edges
  //   std::set<EdgeType> NewConcaveE;
  //   {
  //     std::vector<EdgeType> CT;
  //     MapConcaveFeaturesOnTetraM(D, CT);
  //     for (auto &E : CT)
  //       NewConcaveE.insert(SortedE(E.first, E.second));
  //   }
  //   // the foils
  //   FU::TransferFoils(OldFoils, D.TetraInternalFaces, D.VertPos,
  //                     D.InternalFacesFrameField, D.Graph.NumNodes(),
  //                     FoilOfNode);
  //   // the chains
  //   std::map<int, std::set<int>> OldToNew;
  //   FU::MapChains(OldConcave, D.Graph, D.TetraInternalFaces, D.VertPos,
  //                 NewConcaveE, OldToNew);
  //   for (auto *L : ChainLists) {
  //     std::set<int> New;
  //     for (int c : *L) {
  //       auto It = OldToNew.find(c);
  //       if (It != OldToNew.end())
  //         New.insert(It->second.begin(), It->second.end());
  //     }
  //     L->assign(New.begin(), New.end());
  //   }
  //   // the edges
  //   for (auto *ES : EdgeSets) {
  //     std::set<EdgeType> New;
  //     FU::MapEdges(*ES, D.PolyConnectivity, D.VertPos, New);
  //     ES->swap(New);
  //   }
  //   return NumSplit;
  // }

  // REFINE AROUND THE FOILS (FoilUntangle::RefineAroundFoils): TangentOnly
  // only the edges between foils tangent one edge apart (as for two
  // features joined by an internal edge), otherwise the stars of the
  // vertices of the foils (plus Rings - 1 rings) refined; the graph
  // built again (checked / repaired if it was), the foils, the chains and the
  // edges of the caller found again by position: more freedom for the next
  // traces. After: the caller updates its data. Returns the vertices refined
  static int RefineAroundFoils(Data &D, const InitParam &P,
                               std::vector<int> &FoilOfNode,
                               std::vector<std::vector<int>> &TaskChains,
                               std::vector<std::vector<int> *> &ChainLists,
                               std::vector<std::set<EdgeType> *> &EdgeSets,
                               const typename FoilUntangle<ScalarType>::AfterFn &After,
                               const bool TangentOnly = true,
                               const int Rings = 1,
                               // the edges between different foils instead
                               const bool BetweenFoils = false) {
    typedef FoilUntangle<ScalarType> FU;
    typename FU::MeshRefs M{D.TetraInternalFaces, D.VertPos,
                            D.InternalFacesFrameField, D.Graph,
                            D.PolyConnectivity};
    auto Concave = [&](std::set<EdgeType> &CE) {
      CE.clear();
      std::vector<EdgeType> CT;
      MapConcaveFeaturesOnTetraM(D, CT);
      for (auto &E : CT)
        CE.insert(SortedE(E.first, E.second));
    };
    auto Rebuild = [&](const std::set<int> &Verts) {
      const bool WasChecked = D.HasCheckedGraph;
      int NumSplit = RefineAroundVerts(D, P, Verts);
      if (NumSplit == 0)
        return 0;
      BuildGraph(D, P);
      if (WasChecked)
        CheckAndRepair(D, P);
      return NumSplit;
    };
    // only the edges between tangent foils
    auto RebuildE = [&](const std::set<EdgeType> &Edges) {
      const bool WasChecked = D.HasCheckedGraph;
      std::set<TetraRefine::EdgeKey> Marked;
      for (auto &E : Edges)
        Marked.insert(TetraRefine::Key(E.first, E.second));
      int NumSplit = RefineEdges(D, P, Marked);
      std::cout << "** Edges between tangent foils split: " << NumSplit
                << ", " << D.PolyConnectivity.size() << " tetras now"
                << std::endl;
      if (NumSplit == 0)
        return 0;
      BuildGraph(D, P);
      if (WasChecked)
        CheckAndRepair(D, P);
      return NumSplit;
    };
    return FU::RefineAroundFoils(FoilOfNode, TaskChains, ChainLists, EdgeSets,
                                 M, Concave, Rebuild, RebuildE, After,
                                 TangentOnly, Rings, BetweenFoils);
  }

  // REFINE + UNTANGLE (FoilUntangle::RefineAndUntangle): the decomposer
  // gives the operations on the mesh, the refinement around the contact
  // vertices (RefineAroundVerts) and the graph built again (checked /
  // repaired if it was). FoilOfNode, TaskChains, ChainLists, EdgeSets: see
  // RefineAndUntangle; After: the caller updates its data after the
  // rebuild; Trace: the trace of a task
  static typename FoilUntangle<ScalarType>::Result UntangleFoilsRefine(
      Data &D, const InitParam &P, std::vector<int> &FoilOfNode,
      std::vector<std::vector<int>> &TaskChains,
      std::vector<std::vector<int> *> &ChainLists,
      std::vector<std::set<EdgeType> *> &EdgeSets,
      const typename FoilUntangle<ScalarType>::Param &UP,
      const typename FoilUntangle<ScalarType>::AfterFn &After,
      typename FoilUntangle<ScalarType>::TraceFn Trace) {
    typedef FoilUntangle<ScalarType> FU;
    typename FU::MeshRefs M{D.TetraInternalFaces, D.VertPos,
                            D.InternalFacesFrameField, D.Graph,
                            D.PolyConnectivity};
    auto Concave = [&](std::set<EdgeType> &CE) {
      CE.clear();
      std::vector<EdgeType> CT;
      MapConcaveFeaturesOnTetraM(D, CT);
      for (auto &E : CT)
        CE.insert(SortedE(E.first, E.second));
    };
    auto Rebuild = [&](const std::set<int> &Verts) {
      const bool WasChecked = D.HasCheckedGraph;
      int NumSplit = RefineAroundVerts(D, P, Verts);
      if (NumSplit == 0)
        return 0;
      BuildGraph(D, P);
      if (WasChecked)
        CheckAndRepair(D, P);
      return NumSplit;
    };
    return FU::RefineAndUntangle(FoilOfNode, TaskChains, ChainLists, EdgeSets,
                                 M, Concave, UP, Rebuild, After, Trace);
  }

  // UNTANGLE the foils traced one set at a time (FoilUntangle): one foil
  // at a time, the others fixed, a foil touching another with a tangent
  // sheet at its vertices (non manifold) or using a concave face of another
  // set is traced again without those nodes, moved around in a band of the
  // old one with its concave nodes kept (Trace: the trace of a task with
  // some nodes off, a region, hard nodes, given by the caller), kept if it
  // cannot be.
  // FoilOfNode: the task of each M3 node (1 based, 0 none), updated;
  // TaskChains: the concave chains of each task.
  static typename FoilUntangle<ScalarType>::Result
  UntangleFoils(const Data &D, std::vector<int> &FoilOfNode,
                const std::vector<std::vector<int>> &TaskChains,
                const typename FoilUntangle<ScalarType>::Param &UP,
                typename FoilUntangle<ScalarType>::TraceFn Trace) {
    // the concave edges of the tet mesh
    std::vector<EdgeType> CT;
    MapConcaveFeaturesOnTetraM(D, CT);
    std::set<EdgeType> ConcaveE;
    for (auto &E : CT)
      ConcaveE.insert(SortedE(E.first, E.second));
    // (no: the tangency is forbidden on the surface vertices too)
    // // the vertices on the boundary of the tet mesh (the faces of one tetra
    // // only): the foils meet there, no contact counted
    // std::set<int> BoundaryV;
    // {
    //   std::map<std::array<int, 3>, int> FaceCount;
    //   for (auto &T : D.PolyConnectivity)
    //     for (int f = 0; f < 4; f++) {
    //       std::array<int, 3> K;
    //       int j = 0;
    //       for (int i = 0; i < 4; i++)
    //         if (i != f)
    //           K[j++] = T[i];
    //       std::sort(K.begin(), K.end());
    //       FaceCount[K]++;
    //     }
    //   for (auto &FC : FaceCount)
    //     if (FC.second == 1)
    //       BoundaryV.insert(FC.first.begin(), FC.first.end());
    // }
    return FoilUntangle<ScalarType>::Run(FoilOfNode, TaskChains,
                                         D.TetraInternalFaces,
                                         D.InternalFacesFrameField, D.Graph,
                                         ConcaveE, UP, Trace);
  }

  // ------------------------------------------------------------------------
  // BATCH
  // ------------------------------------------------------------------------

  // the surface to remesh / tetrahedralize is there (an OBJ loaded)
  static bool HasInputSurface(const Data &D) {
    return !D.OrigSurfVertPos.empty() && !D.SurfVertPos.empty();
  }

  // BATCH INIT: the checked steps in order. A step not checked runs anyway
  // if its result is missing and a later checked step needs it (a remesh
  // needs a new TetGen, a new tet mesh a new field); the steps that do not
  // apply are skipped (a tet mesh loaded: no remesh, no TetGen)
  static BatchResult BatchInit(Data &D, const InitParam &P) {
    BatchResult R;
    const bool HasSurface = HasInputSurface(D);
    const bool Steps[5] = {P.BatchRemesh && HasSurface,
                           P.BatchTetGen && HasSurface, P.BatchField,
                           P.BatchGraph, P.BatchRepair};
    auto LaterChecked = [&](int k) {
      for (int i = k + 1; i < 5; i++)
        if (Steps[i])
          return true;
      return false;
    };
    std::cout << "*** BATCH INIT" << std::endl;
    // 0: remesh (the pipeline starts again)
    if (Steps[0]) {
      R.Remeshed = RemeshSurface(D, P);
      std::cout << "*** batch: remeshed" << std::endl;
    }
    // 1: TetGen (needed after a remesh, or with the surface only)
    if (HasSurface &&
        (Steps[1] || R.Remeshed || (D.SurfaceOnly && LaterChecked(1)))) {
      R.Tetrahedralized = Tetrahedralize(D, P);
      if (!R.Tetrahedralized) {
        std::cout << "*** batch: TetGen failed, stopped" << std::endl;
        R.Stopped = true;
        return R;
      }
      std::cout << "*** batch: tetrahedralized" << std::endl;
    }
    if (D.SurfaceOnly || D.PolyConnectivity.empty()) {
      std::cout << "*** batch: no tet mesh, stopped" << std::endl;
      R.Stopped = true;
      return R;
    }
    // 2: field (SPH) with the refinements of the parameters
    if (Steps[2] || (!D.HasFrameField && LaterChecked(2))) {
      ComputeField(D, P, true);
      R.FieldComputed = true;
      std::cout << "*** batch: field computed" << std::endl;
    }
    if (!D.HasFrameField) {
      R.Stopped = LaterChecked(2);
      if (R.Stopped)
        std::cout << "*** batch: no field, stopped" << std::endl;
      return R;
    }
    // 3: graph
    if (Steps[3] || (!D.HasGraph && LaterChecked(3))) {
      BuildGraph(D, P);
      R.GraphBuilt = true;
      std::cout << "*** batch: graph built" << std::endl;
    }
    if (!D.HasGraph) {
      R.Stopped = LaterChecked(3);
      if (R.Stopped)
        std::cout << "*** batch: no graph, stopped" << std::endl;
      return R;
    }
    // 4: check + repair
    if (Steps[4]) {
      CheckAndRepair(D, P);
      R.Repaired = true;
      std::cout << "*** batch: checked and repaired" << std::endl;
    }
    std::cout << "*** BATCH INIT done" << std::endl;
    return R;
  }

private:
  static EdgeType SortedE(int a, int b) {
    return EdgeType(std::min(a, b), std::max(a, b));
  }

  // edges of the surface as vertex pairs of the tet mesh (by position);
  // Strict: every edge must be found (assert), otherwise skipped
  static void MapEdgesOnTetraM(const Data &D, const std::vector<EdgeType> &E,
                               std::vector<EdgeType> &Out, bool Strict) {
    Out.clear();
    std::map<CoordType, int> PosIdx;
    for (size_t i = 0; i < D.VertPos.size(); i++)
      PosIdx[D.VertPos[i]] = (int)i;
    for (size_t i = 0; i < E.size(); i++) {
      assert(E[i].first >= 0 && E[i].second >= 0);
      assert(E[i].first < (int)D.SurfVertPos.size());
      assert(E[i].second < (int)D.SurfVertPos.size());
      const CoordType &P0 = D.SurfVertPos[E[i].first];
      const CoordType &P1 = D.SurfVertPos[E[i].second];
      typename std::map<CoordType, int>::const_iterator I0 = PosIdx.find(P0);
      typename std::map<CoordType, int>::const_iterator I1 = PosIdx.find(P1);
      if ((I0 == PosIdx.end()) || (I1 == PosIdx.end())) {
        assert(!Strict);
        continue;
      }
      Out.push_back(SortedE(I0->second, I1->second));
    }
  }

  // no field and no graph any more (new tet mesh)
  static void ResetField(Data &D) {
    D.HasFrameField = false;
    ResetGraph(D);
  }

  // no graph any more (new field or new mesh)
  static void ResetGraph(Data &D) {
    D.HasGraph = false;
    D.HasCheckedGraph = false;
    D.NonManifoldNodev.clear();
  }

  // the laplacian smoothing of the new vertices of a refinement: fixed the
  // old vertices, the new ones next to a feature vertex, the ones on the
  // concave strips / planes and the new ones of their tetras (nothing
  // around the concave chains moves); a fixed vertex moved anyway by the
  // smoothing is put back
  static void SmoothNewVertices(Data &D, size_t NumOldVert,
                                std::vector<EdgeType> &FeaturesTetraM) {
    std::set<int> FixedV;
    for (size_t i = 0; i < NumOldVert; i++)
      FixedV.insert((int)i);
    // the new vertices with an edge to a feature vertex
    {
      std::set<int> FeatV;
      for (auto &E : FeaturesTetraM) {
        FeatV.insert(E.first);
        FeatV.insert(E.second);
      }
      int NumFixedNew = 0;
      for (const auto &T : D.PolyConnectivity)
        for (size_t a = 0; a < T.size(); a++)
          for (size_t b = 0; b < T.size(); b++) {
            if ((a == b) || (T[a] < (int)NumOldVert) ||
                (FeatV.count(T[b]) == 0))
              continue;
            if (FixedV.insert(T[a]).second)
              NumFixedNew++;
          }
      if (NumFixedNew > 0)
        std::cout << "Smoothing: " << NumFixedNew
                  << " new vertices next to the features kept fixed"
                  << std::endl;
    }
    // the vertices on the concave planes (Refine At Concave, without
    // strips) or on the strips (a tet mesh made from a surface), with the
    // feature vertices touching them, and the new vertices of their tetras
    {
      std::set<int> PlaneV;
      int NumCF = 0;
      if (D.ConcaveStripTris.empty())
        NumCF = TetraRefine::ConcavePlaneVertices<ScalarType>(
            D.VertPos, D.PolyConnectivity, FeaturesTetraM, PlaneV);
      int NumOnStrips = TetraRefine::VerticesOnTriangles<ScalarType>(
          D.VertPos, D.ConcaveStripTris, 0, PlaneV);
      {
        std::set<int> FeatOnPlanes;
        for (auto &E : FeaturesTetraM)
          if ((PlaneV.count(E.first) > 0) || (PlaneV.count(E.second) > 0)) {
            FeatOnPlanes.insert(E.first);
            FeatOnPlanes.insert(E.second);
          }
        PlaneV.insert(FeatOnPlanes.begin(), FeatOnPlanes.end());
      }
      int NumFixedNew = 0;
      for (int v : PlaneV)
        if (FixedV.insert(v).second)
          NumFixedNew++;
      int NumNear = 0;
      for (const auto &T : D.PolyConnectivity) {
        bool Touch = false;
        for (int v : T)
          Touch |= (PlaneV.count(v) > 0);
        if (!Touch)
          continue;
        for (int v : T)
          if ((v >= (int)NumOldVert) && FixedV.insert(v).second)
            NumNear++;
      }
      std::cout << "Smoothing: " << NumCF << " faces on the concave planes, "
                << NumOnStrips << " vertices on the strips, " << NumFixedNew
                << " new vertices on them and " << NumNear
                << " new vertices of their tetras kept fixed" << std::endl;
    }
    std::vector<CoordType> PosBefore = D.VertPos;
    Geo::SmoothLaplacianTetMesh(D.VertPos, D.PolyConnectivity, FixedV,
                                FeaturesTetraM, 10);
    int NumMovedFixed = 0, NumMovedOld = 0, NumMoved = 0;
    for (size_t v = 0; v < D.VertPos.size(); v++) {
      if (D.VertPos[v] == PosBefore[v])
        continue;
      NumMoved++;
      if (FixedV.count((int)v) == 0)
        continue;
      NumMovedFixed++;
      if (v < NumOldVert)
        NumMovedOld++;
      D.VertPos[v] = PosBefore[v];
    }
    std::cout << "Smoothed " << D.VertPos.size() - NumOldVert
              << " new vertices: " << NumMoved << " moved, " << NumMovedFixed
              << " of them fixed (" << NumMovedOld << " old), put back"
              << std::endl;
  }

  // what the nodes still failing after the repair are: concave seeds,
  // faces around the concave vertices, nodes of the joint half disks,
  // other; and how many have all three vertices on the surface
  static void PrintStillFailing(const Data &D,
                                const std::vector<EdgeType> &StillFailing) {
    std::set<int> OnE(D.Graph.NodesOnConcaveE.begin(),
                      D.Graph.NodesOnConcaveE.end());
    std::set<int> OnV(D.Graph.NodesOnConcaveEByV.begin(),
                      D.Graph.NodesOnConcaveEByV.end());
    std::set<int> Nodes;
    for (auto &Pr : StillFailing)
      Nodes.insert(Pr.first);
    int NE = 0, NV = 0, NJ = 0, NO = 0, NAllSurf = 0;
    for (int n : Nodes) {
      if (OnE.count(n))
        NE++;
      else if (OnV.count(n))
        NV++;
      else if (D.Connectivity.LastProtected.count(n))
        NJ++;
      else
        NO++;
      bool AllSurf = true;
      for (int k = 0; k < 3; k++)
        AllSurf &= D.Graph.NodeBorderV[n][k];
      if (AllSurf)
        NAllSurf++;
    }
    std::cout << "   still failing: " << Nodes.size() << " nodes: " << NE
              << " concave seeds, " << NV << " concave by vertex, " << NJ
              << " joint half disks, " << NO << " other; " << NAllSurf
              << " with the three vertices on the surface" << std::endl;
  }
};

#endif
