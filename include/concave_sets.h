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

#ifndef CONCAVE_SETS_H
#define CONCAVE_SETS_H

// SETS OF CONCAVE CHAINS that should be traced together, by DIJKSTRA ON THE
// M6 GRAPH (Geo::M6LabelGraphInitialize::InitM6: a node for each internal
// face and each of the six oriented directions of the field, the arcs
// follow the direction across the faces: the streamlines).
// - PORTS of a concave node (M3 node: a face and the M3 direction normal to
//   its sheet): the M6 nodes in the plane of the sheet (ToM3 contains the
//   sheet) of its face and of the faces of its sheet within PortRings rings
//   in the M3 graph (the M6 nodes of the faces touching the surface are
//   tangent, no arc: the ports go a little inside).
// - for each chain, Dijkstra from the ports of all its nodes (multi source,
//   LabelGraphFuctions::Dijkstra): for each node of the chain (the source)
//   the closest port of ANOTHER chain reached and the closest exit (an M6
//   node with an exit label, not touching the vertices of the chain itself).
// - DIRECTION of the ports (topology, the rings of the sheet): a port whose
//   M6 arcs go to faces of lower ring points TO the concave edge, to higher
//   rings (or out of the rings) AWAY from it, otherwise along it. The paths
//   leave a chain only by its ports not pointing to it, and arrive at
//   another chain only by its ports not pointing away (a path arriving
//   from BEHIND the concave edge does not count). The M6 graph is
//   symmetric (the reverse of a path, opposite directions, same cost): the
//   reverse of a path leaving A and entering B leaves B and enters A.
// - the paths stay on ONE SHEET: the sheet of a face is the axis of its
//   frame closest to its normal, the arcs of the M6 graph to a face of the
//   other sheet through their direction are disabled (otherwise the paths
//   zig-zag between the two sheets and drift to a parallel one beside),
//   the ports are on the faces of the sheet of their concave node: the
//   chains reached are parallel by construction (no angle).
// - a node links its chain to the other one if the other chain is within
//   Ratio times its exit (or it reaches no exit) and the link is MUTUAL: the
//   concave node reached has its own closest concave node in the first
//   chain (minimum in the two senses); the chains linked (directly or not,
//   MinLinks nodes for a pair) are a set.
// Chains: the labels of the concave nodes (NodesOnConcaveELabel, the groups
// by M3 direction, as in the list of the GUI).

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <utility>
#include <vector>
#include <field_graph/initialize_frame_graph_M12.h>
#include <polyline_fitting.h>

template <class ScalarType> class ConcaveSets {
public:
  typedef Geo::Point3<ScalarType> CoordType;
  typedef Geo::LabelNeighOrientedGraph<ScalarType> GraphType;

  // direction of a port relative to its concave edge
  enum { ToEdge = -1, Along = 0, AwayEdge = 1 };

  struct Param {
    // a concave chain is linked if reached within Ratio times the exit
    ScalarType Ratio = 1.5;
    // links of a pair of chains needed to put them in the same set
    int MinLinks = 1;
    // rings of the sheet (M3 graph) around a concave node for its ports
    // (NOT USED: the ports are on the face of the concave node)
    int PortRings = 2;
    // the M6 graph links a face to the faces within these steps across
    // internal edges (1: sharing an edge; 2: also their neighbours ...)
    // (1: the right compromise, 2 many more arcs)
    int JumpRings = 1;
    // the paths on ONE sheet (the arcs to a face of the other sheet through
    // their direction disabled). With the ports on the face of the concave
    // node only, on a coarse mesh no neighbour of that face may be of its
    // sheet: no path at all
    bool OneSheetPaths = false;
    // the Dijkstra on the M12 graph (face, direction, NORMAL): a path stays
    // on its sheet and arrives only at the side of a chain with the same
    // normal (on M6 a line arrived also at the side of the other sheet
    // through it)
    bool UseM12 = true;
    // mutual link at NODE level (the node reached has its closest in the
    // chain leaving) instead of chain level (some node of the other chain)
    bool NodeMutual = true;
    // most deviation of a step of the M6 graph from its direction (degrees,
    // InitM6 MaxDrift; its default 120 lets the paths turn anywhere)
    ScalarType MaxDrift = 60;
    // the other concave node must be PARALLEL in M3: the normals of the two
    // sheets (their M3 directions of the field) within this angle (degrees)
    ScalarType MaxNormalAngle = 30;
    // the ports along the concave edge (neither to it nor away) also to
    // leave and enter a chain: false, only the front leaves and only the
    // opposite of the front enters (a path sliding along the edge, from the
    // side, does not enter)
    bool AlongPorts = false;
    // (debug) the chain (label) whose concave nodes are explained in the
    // console: ports, closest concave node, exit, link and why (-1: none)
    int ExplainChain = -1;
    // the path must stay on the SHEET of the concave node it leaves: its
    // displacement along the normal of the sheet (carried along the path)
    // at most this many mean edge lengths. The M6 paths drift sideways
    // (MaxDrift each step): without this a path reaches a parallel sheet
    // beside (the next concave chain, parallel but another foil)
    ScalarType MaxSheetOffset = 1.5;
    // the distances to the other chain and to the exit: the length of the
    // path (face barycenters) smoothed by local Bezier fitting
    // (BezierFitting::SmoothLocalBezierPolyline), not the sum of the steps
    // of the graph: the zig-zag of the path on the mesh (different after a
    // remeshing) does not count
    bool SmoothDist = true;
  };

  // a link of one concave node: the node of the other chain reached
  struct Link {
    int FromNode = -1, ToNode = -1;
    int FromChain = -1, ToChain = -1;
    ScalarType DConc = -1;
    // the closest exit (-1: none reached)
    ScalarType DExit = -1;
    // the largest displacement of the path off the sheet (mean edge lengths)
    ScalarType Offset = 0;
    // the path (face barycenters, for the drawing)
    std::vector<CoordType> Path;
    // the path to the closest exit (the one compared with Ratio), drawing
    std::vector<CoordType> ExitPath;
  };

  struct Result {
    // the chains of each set (sets by decreasing size)
    // (now: the most constrained first, more chains; with the same number
    // of chains the shorter first, SetSize)
    std::vector<std::vector<int>> Sets;
    // the size of each chain: the sum of the distances of its concave nodes
    // to their closest exit (the Dijkstra on the sheet, M12) and their
    // number; of each set the AVERAGE distance (an estimate of how far its
    // foil goes)
    std::vector<ScalarType> ChainSize, SetSize;
    std::vector<int> ChainCount;
    // the set of each chain
    std::vector<int> SetOfChain;
    // the links found (one for each linked concave node)
    std::vector<Link> Links;
    // (debug) the paths to the closest exit of the nodes of the chain
    // explained (Param::ExplainChain), linked or not
    std::vector<std::vector<CoordType>> ExplainExitPaths;
    // per pair of chains: number of linking nodes
    std::map<std::pair<int, int>, int> PairLinks;
    // pairs of chains linked in one sense only (not joined)
    int NumOneSense = 0;
    // links not mutual because the node reached has no front leaving
    int NumTargetNoFront = 0;
    std::set<std::pair<int, int>> OneSensePairs;
    // concave nodes linked / reaching only an exit / nothing / no port
    int NumLinked = 0, NumOnlyExit = 0, NumNothing = 0, NumNoPort = 0;
    // closest concave reached, but not mutual (the other closer to a third
    // chain)
    int NumNotMutual = 0;
    // concave nodes with their front (a face edge on the concave edges)
    int NumWithFront = 0;
    // ports by direction (to the edge, along it, away from it), concave
    // nodes without a port to leave (no front port: tangent in M6?)
    int NumPortsTo = 0, NumPortsAlong = 0, NumPortsAway = 0, NumNoFront = 0;
    // closer concave nodes reached off the sheet (skipped)
    int NumOffSheet = 0;
    // DEBUG DRAWING: segments from DbgPos along DbgDir (unit, a direction of
    // the field), of kind DbgKind (see the enum DbgKinds): the ports with
    // their direction, the six directions of the face of each concave node
    std::vector<CoordType> DbgPos, DbgDir;
    std::vector<int> DbgKind;
  };

  // kinds of the debug segments
  enum DbgKinds {
    // ports: to the edge (enter), away from it (leave), along it
    DbgPortTo = 0,
    DbgPortAway = 1,
    DbgPortAlong = 2,
    // the six directions of the face of a concave node: the front, the
    // front but TANGENT in M6 (no port can leave with it), tangent, exit,
    // the others
    DbgFront = 3,
    DbgFrontTangent = 4,
    DbgTangent = 5,
    DbgExit = 6,
    DbgOther = 7,
    DbgNumKinds = 8
  };

  // G3: the M3 graph (the concave nodes and their labels), G6: the M6 graph
  // on the same internal faces and field. ConcaveE: the concave edges of
  // the tet mesh (sorted pairs of vertices), for the FRONT of each concave
  // node (without them the directions of the ports by the rings only)
  template <class FrameType>
  static void Compute(const GraphType &G3, const GraphType &G6In,
                      const std::vector<CoordType> &VertPos,
                      const std::vector<std::vector<int>> &Faces,
                      const std::vector<FrameType> &FacesFrameField,
                      const Param &P, Result &R,
                      const std::set<std::pair<int, int>> *ConcaveE = nullptr,
                      const std::set<std::pair<int, int>> *SingE = nullptr) {
    R = Result();
    auto Bary = [&](int f) {
      const std::vector<int> &T = Faces[f];
      return (VertPos[T[0]] + VertPos[T[1]] + VertPos[T[2]]) *
             ((ScalarType)1 / 3);
    };

    // THE SHEET OF EACH FACE (topological, no threshold): the axis of its
    // frame closest to its normal. A path of the M6 graph with direction d
    // goes through faces containing d, of the TWO sheets through d, one
    // after the other (the zig-zag): a step on a face of the other sheet
    // moves along the normal of the first one, and so the path drifts to a
    // parallel sheet beside (another concave chain, parallel but another
    // foil). The arcs changing the sheet are disabled (the axis of the
    // sheet of the face carried to the next frame must be the axis of the
    // sheet of the next face): the paths stay on one sheet
    std::vector<int> FaceAxis(Faces.size(), -1);
    std::vector<CoordType> FaceNormals;
    Geo::ComputeFaceNormals(VertPos, Faces, FaceNormals);
    for (size_t f = 0; f < Faces.size(); f++) {
      // (degenerate face: no sheet)
      if (!(FaceNormals[f].Norm() > 0))
        continue;
      FaceAxis[f] = FacesFrameField[f].BestM3DirectionI(FaceNormals[f]);
    }
    // the face of a concave node: the sheet of its node (by construction:
    // the paths leave and arrive there)
    for (size_t i = 0; i < G3.NodesOnConcaveE.size(); i++) {
      int n = G3.NodesOnConcaveE[i];
      if ((n < 0) || !G3.IsEnabled(n))
        continue;
      FaceAxis[Field::FrameFieldM3Graph::ElemOfNode(n)] =
          Field::FrameFieldM3Graph::DirOfNode(n);
    }
    GraphType G6Sheet(G6In);
    int NumArcsOff = 0, NumArcsOn = 0, NumArcsSing = 0;
    {
      std::vector<int> NN;
      std::vector<ScalarType> NW;
      std::vector<bool> NA;
      for (int n = 0; n < (int)G6Sheet.NumNodes(); n++) {
        const int f0 = Field::FrameFieldGraph::PolyOfNode(n);
        for (int l = 0; l < 3; l++) {
          G6Sheet.AllNeigh(n, l, NN, NW, NA);
          if (NN.empty())
            continue;
          G6Sheet.ClearNeighbor(n, l);
          // across a SINGULAR edge the sheet is not defined (going around
          // it the axes rotate: a path came back on a sheet turned by 90
          // degrees, linking a chain the other way): no arc across it
          bool SingL = false;
          if (SingE != nullptr) {
            const std::vector<int> &F0 = Faces[f0];
            int a = F0[l], b = F0[(l + 1) % F0.size()];
            SingL = (SingE->count(std::make_pair(std::min(a, b),
                                                 std::max(a, b))) > 0);
          }
          for (size_t i = 0; i < NN.size(); i++) {
            const int f1 = Field::FrameFieldGraph::PolyOfNode(NN[i]);
            bool Same = (FaceAxis[f0] >= 0) && (FaceAxis[f1] >= 0) &&
                        ((FacesFrameField[f1].FollowDirection(
                              FacesFrameField[f0], FaceAxis[f0]) %
                          3) == FaceAxis[f1]);
            // (the filter off: every arc kept)
            if (!P.OneSheetPaths)
              Same = true;
            if (SingL && NA[i] && Same) {
              NumArcsSing++;
              Same = false;
            }
            if (NA[i]) {
              if (Same)
                NumArcsOn++;
              else
                NumArcsOff++;
            }
            // (kept, disabled when it changes the sheet)
            G6Sheet.AddNeighbour(n, NN[i], l, NW[i], NA[i] && Same, false);
          }
        }
      }
    }
    std::cout << "** Concave sets: M6 arcs on one sheet " << NumArcsOn
              << ", changing sheet " << NumArcsOff << " (disabled), "
              << NumArcsSing << " of them across a singular edge" << std::endl;
    const GraphType &G6 = G6Sheet;
    // the graph of the Dijkstra: M12 from M6 (or M6), its nodes from the M6
    // ones (with the normal axis) and their faces
    typedef Geo::M12LabelGraph<ScalarType, FrameType> M12;
    GraphType G12;
    if (P.UseM12)
      M12::FromM6(G6, FacesFrameField, G12);
    const GraphType &GD = P.UseM12 ? G12 : G6;
    auto ToGD = [&](int N6, int Axis) {
      return P.UseM12 ? M12::FromM6Node(N6, Axis) : N6;
    };
    auto FaceOfGD = [&](int N) {
      return P.UseM12 ? M12::FaceOfNode(N)
                      : Field::FrameFieldGraph::PolyOfNode(N);
    };
    // the concave nodes (on an edge) with their chain
    std::vector<int> CNode, CChain;
    int NumChains = 0;
    for (size_t i = 0; i < G3.NodesOnConcaveE.size(); i++) {
      if (i >= G3.NodesOnConcaveELabel.size())
        continue;
      int L = G3.NodesOnConcaveELabel[i];
      if ((L < 0) || !G3.IsEnabled(G3.NodesOnConcaveE[i]))
        continue;
      CNode.push_back(G3.NodesOnConcaveE[i]);
      CChain.push_back(L);
      NumChains = std::max(NumChains, L + 1);
    }

    // the normal of the sheet of each concave node (its M3 direction)
    std::vector<CoordType> CNormal(CNode.size());
    for (size_t c = 0; c < CNode.size(); c++) {
      int f = Field::FrameFieldM3Graph::ElemOfNode(CNode[c]);
      int d = Field::FrameFieldM3Graph::DirOfNode(CNode[c]);
      CNormal[c] = FacesFrameField[f].GetDirection(d);
      CNormal[c].Normalize();
    }
    // the mean edge length of the faces (the unit of MaxSheetOffset)
    ScalarType AvgE = 0;
    {
      size_t NumE = 0;
      for (size_t f = 0; f < Faces.size(); f += 7)
        for (size_t j = 0; j < Faces[f].size(); j++) {
          AvgE += (VertPos[Faces[f][j]] -
                   VertPos[Faces[f][(j + 1) % Faces[f].size()]])
                      .Norm();
          NumE++;
        }
      if (NumE > 0)
        AvgE /= (ScalarType)NumE;
    }
    // the largest displacement off the sheet of normal N0 (at the start) of
    // a path of M6 nodes: the normal carried face by face (the closest
    // axis of each frame, same sign), the steps between the barycenters
    // projected on it, summed (in mean edge lengths)
    auto SheetOffset = [&](const std::vector<int> &Seq, CoordType N) {
      ScalarType Off = 0, MaxOff = 0;
      for (size_t k = 0; k + 1 < Seq.size(); k++) {
        int f0 = FaceOfGD(Seq[k]);
        int f1 = FaceOfGD(Seq[k + 1]);
        CoordType Nf = FacesFrameField[f0].GetDirection(
            FacesFrameField[f0].BestDirectionI(N));
        Nf.Normalize();
        N = Nf;
        Off += Geo::Dot(Bary(f1) - Bary(f0), N);
        MaxOff = std::max(MaxOff, (ScalarType)std::fabs(Off));
      }
      return (AvgE > 0) ? MaxOff / AvgE : MaxOff;
    };
    std::vector<ScalarType> BestOffset(CNode.size(), 0);
    // THE GEOMETRIC LENGTH of a path of graph nodes: the face barycenters,
    // smoothed by local Bezier fitting (endpoints fixed), the length of the
    // polyline. Smoothed: the smoothed points (for the drawing)
    auto SmoothLength = [&](const std::vector<int> &Seq,
                            std::vector<CoordType> *Smoothed) {
      std::vector<CoordType> Pts;
      for (int n : Seq) {
        CoordType B = Bary(FaceOfGD(n));
        if (Pts.empty() || (Pts.back() != B))
          Pts.push_back(B);
      }
      // (window of 9 points, cubic, 3 iterations: as the separatrices)
      const int Win = std::min(9, (int)Pts.size());
      if (Win >= 5)
        Pts = Geo::BezierFitting<ScalarType>::SmoothLocalBezierPolyline(
            Pts, 3, Win, 3, true, false);
      ScalarType L = 0;
      for (size_t k = 0; k + 1 < Pts.size(); k++)
        L += (Pts[k + 1] - Pts[k]).Norm();
      if (Smoothed != nullptr)
        *Smoothed = Pts;
      return L;
    };
    std::vector<int> BestExitNode(CNode.size(), -1);
    // the path to the closest exit of each concave node (drawing)
    std::vector<std::vector<CoordType>> ExitPathOf(CNode.size());
    const ScalarType CosPar =
        std::cos(P.MaxNormalAngle * (ScalarType)M_PI / (ScalarType)180);
    int NumNotParallel = 0;

    // PORTS of each concave node (index in CNode), with their direction
    // (ToEdge, Along, AwayEdge)
    std::vector<std::vector<int>> Ports(CNode.size());
    std::vector<std::vector<int>> PortDir(CNode.size());
    std::vector<int> Neigh;
    for (size_t c = 0; c < CNode.size(); c++) {
      std::set<int> Sheet;
      // the ring of each face of the sheet
      std::map<int, int> FaceRing;
      // the FRONT of the concave node, TOPOLOGICAL: of the six M6
      // directions of the face of the node (an edge on the concave edge)
      // two go along the edge, two out of the sheet, one to the edge (out of
      // the volume, over the surface) and its opposite, the only one into
      // the volume in the sheet: the front. Carried to the faces of the
      // rings along the arcs of the sheet (FollowDirection, as the arcs of
      // the M6 graph): FrontDir of each face of the rings
      const int f0 = Field::FrameFieldM3Graph::ElemOfNode(CNode[c]);
      std::map<int, int> FrontDir;
      if (ConcaveE != nullptr) {
        const std::vector<int> &T = Faces[f0];
        for (size_t e = 0; e < T.size(); e++) {
          int a = T[e], b = T[(e + 1) % T.size()];
          if (ConcaveE->count(std::make_pair(std::min(a, b), std::max(a, b))) ==
              0)
            continue;
          CoordType Mid = (VertPos[a] + VertPos[b]) * (ScalarType)0.5;
          // the direction to the concave edge, its opposite the front
          // int DEdge = FacesFrameField[f0].BestDirectionI(Mid - Bary(f0));
          // (among the four in the plane of the sheet of the node: its
          // normal is the axis of its M3 direction)
          const int NAxis = Field::FrameFieldM3Graph::DirOfNode(CNode[c]);
          int DEdge = -1;
          ScalarType BestD = 0;
          for (int d = 0; d < 6; d++) {
            if ((d % 3) == NAxis)
              continue;
            ScalarType Dt =
                Geo::Dot(FacesFrameField[f0].GetDirection(d), Mid - Bary(f0));
            if ((DEdge < 0) || (Dt > BestD)) {
              BestD = Dt;
              DEdge = d;
            }
          }
          FrontDir[f0] = (DEdge + 3) % 6;
          break;
        }
      }
      const bool HasFront = !FrontDir.empty();
      if (HasFront)
        R.NumWithFront++;
      // (debug) the six directions of the face of the node
      for (int d = 0; d < 6; d++) {
        int n6 = Field::FrameFieldGraph::NodeOfPolyFrame(f0, d);
        if ((n6 < 0) || (n6 >= (int)G6.NumNodes()))
          continue;
        const bool Tang = (G6.NodeType(n6) == Geo::TangentDomain);
        const bool IsFront = HasFront && (FrontDir[f0] == d);
        int K = DbgOther;
        if (IsFront)
          K = Tang ? DbgFrontTangent : DbgFront;
        else if (Tang)
          K = DbgTangent;
        else if (G6.HasExitLabel(n6))
          K = DbgExit;
        R.DbgPos.push_back(Bary(f0));
        R.DbgDir.push_back(FacesFrameField[f0].GetDirection(d));
        R.DbgKind.push_back(K);
      }
      std::vector<int> Front(1, CNode[c]);
      Sheet.insert(CNode[c]);
      FaceRing[f0] = 0;
      // for (int r = 0; r < P.PortRings; r++) {
      // (NO RINGS: the ports are the nodes of the face of the concave node
      // itself, its front leaving and the opposite arriving (the exit on the
      // concave edge); the M6 graph has more directions by its jumps)
      for (int r = 0; r < 0; r++) {
        std::vector<int> Next;
        for (int n : Front) {
          G3.ActiveNeigh(n, Neigh);
          const int fa = Field::FrameFieldM3Graph::ElemOfNode(n);
          for (int m : Neigh)
            if (!G3.IsDeviationArc(n, m) && Sheet.insert(m).second) {
              Next.push_back(m);
              const int fb = Field::FrameFieldM3Graph::ElemOfNode(m);
              FaceRing.insert(std::make_pair(fb, r + 1));
              auto It = FrontDir.find(fa);
              if ((It != FrontDir.end()) && (FrontDir.count(fb) == 0))
                FrontDir[fb] = FacesFrameField[fb].FollowDirection(
                    FacesFrameField[fa], It->second);
            }
        }
        Front.swap(Next);
      }
      // the faces out of the rings: one ring more
      auto RingOf = [&](int f) {
        auto It = FaceRing.find(f);
        return (It != FaceRing.end()) ? It->second : (P.PortRings + 1);
      };
      // // the FRONT of the concave node: the face of the node has an edge on
      // // the concave edge and goes into the volume from it; the sheet goes
      // // on also BEHIND the edge, under the surface face in its plane (the
      // // rings decrease to the edge also from there, they do not tell the
      // // two sides). Front: in the plane of the sheet, orthogonal to the
      // // edge, towards the third vertex of the face
      // const int f0 = Field::FrameFieldM3Graph::ElemOfNode(CNode[c]);
      // bool HasFront = false;
      // CoordType Mid, Front;
      // ScalarType EdgeLen = 0;
      // if (ConcaveE != nullptr) {
      //   const std::vector<int> &T = Faces[f0];
      //   for (size_t e = 0; (e < T.size()) && !HasFront; e++) {
      //     int a = T[e], b = T[(e + 1) % T.size()];
      //     if (ConcaveE->count(std::make_pair(std::min(a, b), std::max(a, b))) ==
      //         0)
      //       continue;
      //     CoordType Dir = VertPos[b] - VertPos[a];
      //     EdgeLen = Dir.Norm();
      //     if (EdgeLen <= 0)
      //       continue;
      //     Dir = Dir / EdgeLen;
      //     Mid = (VertPos[a] + VertPos[b]) * (ScalarType)0.5;
      //     Front = Bary(f0) - Mid;
      //     Front = Front - Dir * Geo::Dot(Front, Dir);
      //     Front = Front - CNormal[c] * Geo::Dot(Front, CNormal[c]);
      //     if (Front.Norm() > 0) {
      //       Front.Normalize();
      //       HasFront = true;
      //     }
      //   }
      // }
      // if (HasFront)
      //   R.NumWithFront++;
      std::map<int, int> PS;
      for (int m3 : Sheet) {
        int f = Field::FrameFieldM3Graph::ElemOfNode(m3);
        // only the faces of this sheet (the paths stay on the sheet of their
        // faces)
        // (the face of the concave node: its sheet by construction)
        if ((m3 != CNode[c]) &&
            (FaceAxis[f] != Field::FrameFieldM3Graph::DirOfNode(m3)))
          continue;
        for (int d = 0; d < 6; d++) {
          int n6 = Field::FrameFieldGraph::NodeOfPolyFrame(f, d);
          if ((n6 < 0) || (n6 >= (int)G6.NumNodes()) || !G6.IsEnabled(n6) ||
              (G6.NodeType(n6) == Geo::TangentDomain))
            continue;
          // in the plane of the sheet of m3
          std::vector<int> M3s;
          Field::FrameFieldGraph::ToM3(n6, M3s);
          if (std::find(M3s.begin(), M3s.end(), m3) == M3s.end())
            continue;
          // direction: the rings of the faces its arcs go to (none: it
          // ends on the surface, at the concave edge)
          int r0 = RingOf(f);
          G6.ActiveNeigh(n6, Neigh);
          int Dir = Along;
          auto FD = FrontDir.find(f);
          if (FD != FrontDir.end()) {
            // the front of the face: away from the edge (a path arriving
            // with it comes from behind), its opposite to the edge, the
            // other two in the sheet along the edge
            if (d == FD->second)
              Dir = AwayEdge;
            else if (d == (FD->second + 3) % 6)
              Dir = ToEdge;
          } else {
            // (no concave edge found: by the rings)
            int Sum = 0;
            for (int m6 : Neigh)
              Sum += RingOf(Field::FrameFieldGraph::PolyOfNode(m6)) - r0;
            // (no arc at the first ring: towards the concave edge; farther,
            // on another part of the surface: along)
            if ((Neigh.empty() && (r0 == 0)) || (!Neigh.empty() && (Sum < 0)))
              Dir = ToEdge;
            else if (Sum > 0)
              Dir = AwayEdge;
          }
          PS[n6] = Dir;
          // (debug) the port with its direction
          R.DbgPos.push_back(Bary(f));
          R.DbgDir.push_back(FacesFrameField[f].GetDirection(d));
          R.DbgKind.push_back((Dir == ToEdge)     ? DbgPortTo
                              : (Dir == AwayEdge) ? DbgPortAway
                                                  : DbgPortAlong);
        }
      }
      bool AnyAway = false;
      for (auto &PD : PS) {
        Ports[c].push_back(PD.first);
        PortDir[c].push_back(PD.second);
        if (PD.second == ToEdge)
          R.NumPortsTo++;
        else if (PD.second == AwayEdge) {
          R.NumPortsAway++;
          AnyAway = true;
        } else
          R.NumPortsAlong++;
      }
      if (!AnyAway)
        R.NumNoFront++;
      if (Ports[c].empty())
        R.NumNoPort++;
    }

    // the exits of the M6 graph (not the arrivals at the concave edges: the
    // ports entering the chains, exits of the graph too)
    std::set<int> InPorts;
    for (size_t c = 0; c < CNode.size(); c++)
      for (size_t k = 0; k < Ports[c].size(); k++)
        if (PortDir[c][k] == ToEdge)
          InPorts.insert(Ports[c][k]);
    std::vector<int> ExitN;
    for (size_t n = 0; n < G6.NumNodes(); n++)
      if (G6.IsEnabled((int)n) && G6.HasExitLabel((int)n) &&
          (InPorts.count((int)n) == 0)) {
        // (an exit on a concave edge only: an arrival at a chain, not an
        // exit, whatever the face)
        bool OnlyConcave = (ConcaveE != nullptr);
        if (OnlyConcave) {
          const std::vector<int> &F =
              Faces[Field::FrameFieldGraph::PolyOfNode((int)n)];
          bool Any = false;
          for (int l = 0; l < 3; l++) {
            if (!G6.IsExitLabel((int)n, l))
              continue;
            Any = true;
            int a = F[l], b = F[(l + 1) % F.size()];
            if (ConcaveE->count(std::make_pair(std::min(a, b),
                                               std::max(a, b))) == 0)
              OnlyConcave = false;
          }
          OnlyConcave = OnlyConcave && Any;
        }
        // (on M12 the two nodes of the M6 exit, both normals)
        if (!OnlyConcave) {
          if (!P.UseM12)
            ExitN.push_back((int)n);
          else
            for (int Ax = 0; Ax < 3; Ax++) {
              int N12 = M12::FromM6Node((int)n, Ax);
              if (N12 >= 0)
                ExitN.push_back(N12);
            }
        }
      }

    // the ports of each chain (port -> concave node): the ones to leave it
    // (not pointing to the edge) and the ones to enter it (not pointing away)
    // std::vector<std::map<int, int>> ChainPorts(NumChains);
    // for (size_t c = 0; c < CNode.size(); c++)
    //   for (int p : Ports[c])
    //     ChainPorts[CChain[c]].insert(std::make_pair(p, (int)c));
    std::vector<std::map<int, int>> ChainPorts(NumChains), ChainIn(NumChains);
    for (size_t c = 0; c < CNode.size(); c++)
      for (size_t k = 0; k < Ports[c].size(); k++) {
        // (the node of the graph of the Dijkstra: on M12 with the normal of
        // the sheet of the concave node, its M3 direction)
        const int NAx = Field::FrameFieldM3Graph::DirOfNode(CNode[c]);
        const int PN = ToGD(Ports[c][k], NAx);
        if (PN < 0)
          continue;
        // if (PortDir[c][k] != ToEdge)
        if ((PortDir[c][k] == AwayEdge) ||
            (P.AlongPorts && (PortDir[c][k] == Along)))
          ChainPorts[CChain[c]].insert(std::make_pair(PN, (int)c));
        // if (PortDir[c][k] != AwayEdge)
        if ((PortDir[c][k] == ToEdge) ||
            (P.AlongPorts && (PortDir[c][k] == Along)))
          ChainIn[CChain[c]].insert(std::make_pair(PN, (int)c));
      }

    std::vector<ScalarType> BestConc(CNode.size(), -1), BestExit(CNode.size(),
                                                                 -1);
    std::vector<int> BestTo(CNode.size(), -1), BestToChain(CNode.size(), -1),
        BestPort(CNode.size(), -1), BestToIdx(CNode.size(), -1);
    std::vector<std::vector<int>> BestPath(CNode.size());

    Geo::TMark TempMark;
    for (int L = 0; L < NumChains; L++) {
      if (ChainPorts[L].empty())
        continue;
      // the vertices of the chain (its exits do not count)
      std::set<int> OwnV;
      for (size_t c = 0; c < CNode.size(); c++)
        if (CChain[c] == L)
          for (int v : Faces[Field::FrameFieldM3Graph::ElemOfNode(CNode[c])])
            OwnV.insert(v);
      typename Geo::Geodesic<ScalarType>::GeodesicParam GeoP;
      for (auto &PC : ChainPorts[L])
        GeoP.Seeds.push_back(PC.first);
      Geo::LabelGraphFuctions<ScalarType>::Dijkstra(GD, TempMark, GeoP);
      const ScalarType Inf = std::numeric_limits<ScalarType>::max();
      // the source concave node of a reached M6 node
      auto SourceNode = [&](int n6) {
        int s = GeoP.Source[n6];
        auto It = ChainPorts[L].find(s);
        return (It != ChainPorts[L].end()) ? It->second : -1;
      };
      // the candidates of each concave node of the chain: (distance, port,
      // concave node of the port), checked in order of distance below
      std::map<int, std::vector<std::pair<ScalarType, std::pair<int, int>>>>
          Cand;
      // other chains
      for (int L2 = 0; L2 < NumChains; L2++) {
        if (L2 == L)
          continue;
        // (only entering the other chain, not from behind)
        for (auto &PC : ChainIn[L2]) {
          int p = PC.first;
          if (GeoP.Dist[p] >= Inf)
            continue;
          int c = SourceNode(p);
          if (c < 0)
            continue;
          // // the same sheet direction (parallel in M3), not a crossing one
          // if (std::fabs(Geo::Dot(CNormal[c], CNormal[PC.second])) < CosPar) {
          //   NumNotParallel++;
          //   continue;
          // }
          // (parallel by construction: the path stays on one sheet and the
          // ports are on faces of the sheet of their concave node)
          // if ((BestConc[c] < 0) || (GeoP.Dist[p] < BestConc[c])) {
          //   BestConc[c] = GeoP.Dist[p];
          //   BestTo[c] = CNode[PC.second];
          //   BestToChain[c] = L2;
          //   BestToIdx[c] = PC.second;
          //   BestPort[c] = p;
          // }
          Cand[c].push_back(
              std::make_pair(GeoP.Dist[p], std::make_pair(p, PC.second)));
        }
      }
      // the closest candidate whose path stays on the sheet of the node
      for (auto &CC : Cand) {
        const int c = CC.first;
        std::sort(CC.second.begin(), CC.second.end());
        // (at most 500 tried)
        int Tried = 0;
        for (auto &K : CC.second) {
          if (++Tried > 500)
            break;
          std::vector<int> Seq;
          Geo::Geodesic<ScalarType>::RetrievePath(GeoP, K.second.first, Seq);
          // (the paths stay on one sheet: arcs changing sheet disabled)
          ScalarType Off = SheetOffset(Seq, CNormal[c]);
          // if (Off > P.MaxSheetOffset) {
          //   R.NumOffSheet++;
          //   continue;
          // }
          // BestConc[c] = K.first;
          // (the geometric length of the smoothed path)
          BestConc[c] = P.SmoothDist ? SmoothLength(Seq, nullptr) : K.first;
          BestTo[c] = CNode[K.second.second];
          BestToChain[c] = CChain[K.second.second];
          BestToIdx[c] = K.second.second;
          BestPort[c] = K.second.first;
          BestOffset[c] = Off;
          BestPath[c] = Seq;
          break;
        }
      }
      // exits
      for (int e : ExitN) {
        if (GeoP.Dist[e] >= Inf)
          continue;
        bool Own = false;
        for (int v : Faces[FaceOfGD(e)])
          Own |= (OwnV.count(v) > 0);
        if (Own)
          continue;
        int c = SourceNode(e);
        if (c < 0)
          continue;
        if ((BestExit[c] < 0) || (GeoP.Dist[e] < BestExit[c])) {
          BestExit[c] = GeoP.Dist[e];
          BestExitNode[c] = e;
        }
      }
      // the exits: the geometric length of the smoothed path to the closest
      // (by the graph) one
      // if (P.SmoothDist)
      //   for (size_t c = 0; c < CNode.size(); c++) {
      //     if ((CChain[c] != L) || (BestExitNode[c] < 0))
      //       continue;
      //     std::vector<int> Seq;
      //     Geo::Geodesic<ScalarType>::RetrievePath(GeoP, BestExitNode[c], Seq);
      //     BestExit[c] = SmoothLength(Seq, nullptr);
      //     BestExitNode[c] = -1;
      //   }
      // (also the path kept, for the drawing)
      for (size_t c = 0; c < CNode.size(); c++) {
        if ((CChain[c] != L) || (BestExitNode[c] < 0))
          continue;
        std::vector<int> Seq;
        Geo::Geodesic<ScalarType>::RetrievePath(GeoP, BestExitNode[c], Seq);
        ScalarType SL = SmoothLength(Seq, &ExitPathOf[c]);
        if (P.SmoothDist)
          BestExit[c] = SL;
        else {
          ExitPathOf[c].clear();
          for (int n : Seq)
            ExitPathOf[c].push_back(Bary(FaceOfGD(n)));
        }
        BestExitNode[c] = -1;
      }
    }

    std::cout << "** Concave sets: " << NumNotParallel
              << " other concave nodes reached not parallel in M3 (ignored)"
              << std::endl;
    // the pairs of chains (from, to) of the closest concave node of each
    // node: the link of c to the chain B is MUTUAL if some node of B has
    // its closest concave node in the chain of c (chain level: the node of
    // B reached may have no port of its own leaving, or another closest)
    std::set<std::pair<int, int>> BestPairs;
    for (size_t c = 0; c < CNode.size(); c++)
      if (BestToChain[c] >= 0)
        BestPairs.insert(std::make_pair(CChain[c], BestToChain[c]));
    // (debug) the nodes of the chain explained
    if (P.ExplainChain >= 0)
      for (size_t c = 0; c < CNode.size(); c++)
        if ((CChain[c] == P.ExplainChain) && (ExitPathOf[c].size() > 1))
          R.ExplainExitPaths.push_back(ExitPathOf[c]);
    if (P.ExplainChain >= 0) {
      std::cout << "** Explain chain " << P.ExplainChain << ":" << std::endl;
      for (size_t c = 0; c < CNode.size(); c++) {
        if (CChain[c] != P.ExplainChain)
          continue;
        int NTo = 0, NAway = 0, NAlong = 0;
        for (size_t k = 0; k < PortDir[c].size(); k++)
          if (PortDir[c][k] == ToEdge)
            NTo++;
          else if (PortDir[c][k] == AwayEdge)
            NAway++;
          else
            NAlong++;
        std::cout << "   node " << CNode[c] << " (face "
                  << Field::FrameFieldM3Graph::ElemOfNode(CNode[c])
                  << "): ports away " << NAway << " to " << NTo << " along "
                  << NAlong << "; closest concave " << BestConc[c]
                  << " (chain " << BestToChain[c] << "), exit "
                  << BestExit[c];
        if (BestToChain[c] >= 0)
          std::cout << ", back from chain " << BestToChain[c] << ": "
                    << (BestPairs.count(std::make_pair(BestToChain[c],
                                                       CChain[c])) > 0
                            ? "yes"
                            : "NO");
        std::cout << std::endl;
      }
    }
    // the links in each sense per pair of chains
    std::map<std::pair<int, int>, int> DirAB, DirBA;
    // the links
    for (size_t c = 0; c < CNode.size(); c++) {
      if (Ports[c].empty())
        continue;
      // bool Linked = (BestConc[c] >= 0) &&
      //     ((BestExit[c] < 0) || (BestConc[c] <= P.Ratio * BestExit[c]));
      // LINKED: another concave node parallel in M3 reached by a path of
      // the M6 graph, unless an exit is reached much before it (the other
      // chain farther than Ratio times the exit)
      bool Linked =
          (BestConc[c] >= 0) &&
          ((BestExit[c] < 0) || (BestConc[c] <= P.Ratio * BestExit[c]));
      // MUTUAL: the concave node reached has its closest concave node in the
      // chain of c (the minimum in the two senses)
      // if (Linked && (BestToChain[BestToIdx[c]] != CChain[c])) {
      // (node level: dropped a link when the node of B reached had no
      // port leaving or its closest elsewhere, other nodes of B reaching A)
      // NODE LEVEL (P.NodeMutual): the concave node b reached (owner of the
      // arrival port) has its own closest concave node in the chain of c.
      // The graph is symmetric: the path from c reversed leaves b by its
      // front and arrives at c, so b reaches the chain of c at most as far;
      // b mutual if nothing closer for it. A node b without a front leaving
      // cannot be mutual (counted apart)
      bool Mutual;
      if (P.NodeMutual) {
        const int b = BestToIdx[c];
        Mutual = (b >= 0) && (BestToChain[b] == CChain[c]);
        if (Linked && !Mutual && (b >= 0) && (BestConc[b] < 0))
          R.NumTargetNoFront++;
      } else
        Mutual = (BestPairs.count(std::make_pair(BestToChain[c],
                                                 CChain[c])) > 0);
      if (Linked && !Mutual) {
        R.NumNotMutual++;
        continue;
      }
      if (!Linked) {
        if (BestExit[c] >= 0)
          R.NumOnlyExit++;
        else
          R.NumNothing++;
        continue;
      }
      Link L;
      L.FromNode = CNode[c];
      L.FromChain = CChain[c];
      L.ToNode = BestTo[c];
      L.ToChain = BestToChain[c];
      L.DConc = BestConc[c];
      L.DExit = BestExit[c];
      L.Offset = BestOffset[c];
      // for (int n : BestPath[c])
      //   L.Path.push_back(Bary(FaceOfGD(n)));
      L.ExitPath = ExitPathOf[c];
      // (the smoothed path, the one measured)
      if (P.SmoothDist)
        SmoothLength(BestPath[c], &L.Path);
      else
        for (int n : BestPath[c])
          L.Path.push_back(Bary(FaceOfGD(n)));
      R.Links.push_back(L);
      R.NumLinked++;
      std::pair<int, int> K(std::min(L.FromChain, L.ToChain),
                            std::max(L.FromChain, L.ToChain));
      R.PairLinks[K]++;
      // (the sense of the link: from the smaller chain or from the larger)
      if (L.FromChain == K.first)
        DirAB[K]++;
      else
        DirBA[K]++;
      // NODE MUTUAL: the node reached has its closest concave node in the
      // chain of c, so it reaches back by the same path reversed (the graph
      // is symmetric, same length): the other sense too, even if its own
      // exit is closer (the Ratio is a test of the node leaving, not of the
      // one arriving; without this the pair was linked in one sense only
      // and not joined)
      if (P.NodeMutual) {
        if (L.FromChain == K.first)
          DirBA[K]++;
        else
          DirAB[K]++;
      }
    }

    // the sets: union of the pairs with enough links
    std::vector<int> Parent(NumChains);
    for (int c = 0; c < NumChains; c++)
      Parent[c] = c;
    std::function<int(int)> Find = [&](int c) {
      while (Parent[c] != c)
        c = Parent[c] = Parent[Parent[c]];
      return c;
    };
    for (auto &PL : R.PairLinks)
      if (PL.second >= P.MinLinks) {
        // MUTUAL IN THE TWO SENSES: some node of each chain linked to the
        // other one (one sense only: a single node at the end of a chain
        // reaching the other, no node of the other reaching back)
        if ((DirAB[PL.first] == 0) || (DirBA[PL.first] == 0)) {
          R.NumOneSense++;
          R.OneSensePairs.insert(PL.first);
          continue;
        }
        int a = Find(PL.first.first), b = Find(PL.first.second);
        if (a != b)
          Parent[a] = b;
      }
    std::map<int, std::vector<int>> ByRoot;
    for (int c = 0; c < NumChains; c++)
      ByRoot[Find(c)].push_back(c);
    for (auto &BR : ByRoot)
      R.Sets.push_back(BR.second);
    // std::stable_sort(R.Sets.begin(), R.Sets.end(),
    //                  [](const std::vector<int> &A, const std::vector<int> &B) {
    //                    return A.size() > B.size();
    //                  });
    // THE SIZE of each chain (the sum of the distances of its concave nodes
    // to their closest exit) and of each set: the small sets first (their
    // foils traced first, the big ones can end on them)
    R.ChainSize.assign(NumChains, 0);
    R.ChainCount.assign(NumChains, 0);
    for (size_t c = 0; c < CNode.size(); c++)
      if ((BestExit[c] >= 0) && (CChain[c] >= 0) && (CChain[c] < NumChains)) {
        R.ChainSize[CChain[c]] += BestExit[c];
        R.ChainCount[CChain[c]]++;
      }
    // (the average distance to the exit of the concave nodes of the set)
    auto SizeOf = [&](const std::vector<int> &S) {
      ScalarType Sum = 0;
      int Num = 0;
      for (int c : S) {
        Sum += R.ChainSize[c];
        Num += R.ChainCount[c];
      }
      return (Num > 0) ? Sum / Num : (ScalarType)0;
    };
    // std::stable_sort(R.Sets.begin(), R.Sets.end(),
    //                  [&](const std::vector<int> &A, const std::vector<int> &B) {
    //                    return SizeOf(A) < SizeOf(B);
    //                  });
    // THE ORDER: the most constrained first (more chains), with the same
    // number of chains the shorter first (average distance to the exit)
    std::stable_sort(R.Sets.begin(), R.Sets.end(),
                     [&](const std::vector<int> &A, const std::vector<int> &B) {
                       if (A.size() != B.size())
                         return A.size() > B.size();
                       return SizeOf(A) < SizeOf(B);
                     });
    R.SetSize.clear();
    for (auto &S : R.Sets)
      R.SetSize.push_back(SizeOf(S));
    R.SetOfChain.assign(NumChains, -1);
    for (size_t s = 0; s < R.Sets.size(); s++)
      for (int c : R.Sets[s])
        R.SetOfChain[c] = (int)s;
  }

  static void Print(const Result &R, const Param &P) {
    std::cout << "** Concave sets (M6 dijkstra, ratio " << P.Ratio
              << ", min links " << P.MinLinks << "): " << R.NumLinked
              << " concave nodes reach another chain, " << R.NumOnlyExit
              << " an exit before any other chain, " << R.NumNothing << " nothing, " << R.NumNoPort
              << " without ports, " << R.NumNotMutual
              << " links not mutual (removed, " << R.NumTargetNoFront
              << " of them to a node without a front leaving, "
              << (P.NodeMutual ? "node level" : "chain level") << "); " << R.NumWithFront
              << " concave nodes with their front (the others by the rings); "
              << "ports: " << R.NumPortsTo << " to the edge, " << R.NumPortsAway
              << " away, " << R.NumPortsAlong << " along"
              << (P.AlongPorts ? " (used)" : " (not used)") << "; "
              << R.NumNoFront << " concave nodes without a port away"
              << std::endl;
    // per pair: the linking nodes, the shortest distance and the ratio to
    // its exit
    std::map<std::pair<int, int>, std::pair<ScalarType, ScalarType>> Best;
    // the largest offset off the sheet of the links of the pair
    std::map<std::pair<int, int>, ScalarType> MaxOff;
    for (auto &L : R.Links) {
      std::pair<int, int> K(std::min(L.FromChain, L.ToChain),
                            std::max(L.FromChain, L.ToChain));
      MaxOff[K] = std::max(MaxOff[K], L.Offset);
      auto It = Best.find(K);
      if ((It == Best.end()) || (L.DConc < It->second.first))
        Best[K] = std::make_pair(L.DConc, L.DExit);
    }
    for (auto &PL : R.PairLinks) {
      std::cout << "   chains " << PL.first.first << " - " << PL.first.second
                << ": " << PL.second << " linking nodes";
      auto It = Best.find(PL.first);
      if (It != Best.end()) {
        std::cout << ", shortest " << It->second.first;
        if (It->second.second > 0)
          std::cout << " (exit " << It->second.second << ", ratio "
                    << It->second.first / It->second.second << ")";
        else
          std::cout << " (no exit)";
      }
      std::cout << ", max offset " << MaxOff[PL.first] << " edges";
      std::cout << ((PL.second >= P.MinLinks) ? "" : " (too few)")
                << (R.OneSensePairs.count(PL.first) ? " (ONE SENSE ONLY, not joined)"
                                                    : "")
                << std::endl;
    }
    for (size_t s = 0; s < R.Sets.size(); s++) {
      std::cout << "   set " << s << ":";
      for (int c : R.Sets[s])
        std::cout << " " << c;
      std::cout << std::endl;
    }
  }
};

#endif
