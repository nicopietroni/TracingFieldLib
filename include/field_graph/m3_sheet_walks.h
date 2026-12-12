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

#ifndef M3_SHEET_WALKS
#define M3_SHEET_WALKS

#include "graph.h"
#include "label_graph.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <iostream>
#include <limits>
#include <map>
#include <queue>
#include <set>
#include <string>
#include <vector>

namespace Geo {

// WALKS ON THE M3 GRAPH ALONG AN ORIENTED DIRECTION (the M6 state: a node of
// the M3 graph, i.e. a face and the M3 direction normal to the sheet, plus
// one of the four oriented directions of the field in the plane of the
// sheet). From a point of a face the walk goes straight along the direction
// (the edge of the face hit by the ray), crosses it to the face of the
// regular arc (same sheet, the field transported) that continues it best
// (direction carried across the edge and snapped to the closest in plane
// direction of the next face, best aligned node), and so on: a discrete
// streamline on the sheet. It stops on an exit label (the surface), when no
// arc continues it, when the direction turns more than MaxTurn, when it comes
// back on a node of the same walk. No second graph is needed: the arcs of
// the M3 graph already carry the transport of the field.
// - Sweep: from the seeds the walks along both in plane axes, and from every
//   node reached the walks along the other axis, until every node reached
//   has both axes walked (the walks stop where they meet a node already
//   walked along the same axis): the region of the graph a sheet through
//   the seeds can occupy (a single layer: one continuation per step), with
//   a band of rings around it. It also reaches the sheets closing on
//   themselves (no exit needed).
// - SwitchCandidateEdges: the walks from the nodes on the faces around the
//   singular vertices: the edges of the faces they cross are where a
//   switch line (from a singularity to the surface or to another
//   singularity) can lie.
template <class ScalarType, class FrameType> class M3SheetWalks {
  typedef Point3<ScalarType> CoordType;

public:
  struct Param {
    // the walk stops when the direction turns more than this (degrees)
    ScalarType MaxTurn = 45;
    // at most these steps for each walk
    int MaxSteps = 100000;
  };
  Param Prm;

  M3SheetWalks(const LabelNeighOrientedGraph<ScalarType> &_G,
               const std::vector<CoordType> &_VertPos,
               const std::vector<std::vector<int>> &_Faces,
               const std::vector<FrameType> &_FF)
      : G(_G), VertPos(_VertPos), Faces(_Faces), FF(_FF) {
    FN.resize(Faces.size());
    Bary.resize(Faces.size());
    for (size_t f = 0; f < Faces.size(); f++) {
      const std::vector<int> &T = Faces[f];
      CoordType N = Geo::Cross(VertPos[T[1]] - VertPos[T[0]],
                               VertPos[T[2]] - VertPos[T[0]]);
      N.Normalize();
      FN[f] = N;
      Bary[f] = (VertPos[T[0]] + VertPos[T[1]] + VertPos[T[2]]) *
                ((ScalarType)1 / 3);
    }
  }

  // the direction of the field of index d on face f, in the plane of the face
  CoordType InPlaneDir(int f, int d) const {
    CoordType D = FF[f].GetDirection(d);
    D = D - FN[f] * Geo::Dot(D, FN[f]);
    D.Normalize();
    return D;
  }

  // the M3 direction (index in the frame of its face) of a node
  static int DirOf(int n) {
    int f = Field::FrameFieldM3Graph::ElemOfNode(n);
    for (int d = 0; d < 3; d++)
      if (Field::FrameFieldM3Graph::NodeOfElemDir(f, d) == n)
        return d;
    return -1;
  }

  // the two in plane directions (frame indices) of a node
  static void InPlaneIdx(int n, int &a, int &b) {
    int dn = DirOf(n);
    a = (dn + 1) % 3;
    b = (dn + 2) % 3;
  }

  // a usable node: enabled, not tangent
  bool Usable(int n) const {
    return (n >= 0) && (n < (int)G.NumNodes()) && G.IsEnabled(n) &&
           (G.NodeType(n) != TangentDomain);
  }

  // WALK from node n at P (in its face) along D (in plane, unit). OnNode(m,
  // D) is called on every node reached after the first (D: the direction
  // there); it returns false to stop the walk. Returns the steps done.
  template <class Callback>
  int Walk(int n, CoordType P, CoordType D, Callback OnNode) const {
    const ScalarType CosTurn = std::cos(Prm.MaxTurn * (ScalarType)M_PI / 180);
    std::set<int> Visited;
    Visited.insert(n);
    int EnterEdge = -1;
    for (int step = 0; step < Prm.MaxSteps; step++) {
      int f = Field::FrameFieldM3Graph::ElemOfNode(n);
      ScalarType t;
      int k;
      if (!Exit(f, P, D, EnterEdge, t, k))
        return step;
      // the surface
      if (G.IsExitLabel(n, k))
        return step;
      CoordType Q = P + D * t;
      // the regular arc across the edge k continuing best
      int Best = -1, BestEnter = -1;
      ScalarType BestScore = -std::numeric_limits<ScalarType>::max();
      CoordType BestD = D;
      for (const auto &A : G.N[n][k]) {
        if (!G.ArcActive(A) || A.Deviation || !Usable(A.N))
          continue;
        int g = Field::FrameFieldM3Graph::ElemOfNode(A.N);
        CoordType DG;
        int EE;
        if (!Carry(f, k, g, Q, D, DG, EE))
          continue;
        // the closest in plane direction of the node
        int a, b;
        InPlaneIdx(A.N, a, b);
        ScalarType BestDot = -2;
        CoordType Snap = DG;
        for (int c : {a, b})
          for (int s = -1; s <= 1; s += 2) {
            CoordType C = InPlaneDir(g, c) * (ScalarType)s;
            ScalarType Dt = Geo::Dot(C, DG);
            if (Dt > BestDot) {
              BestDot = Dt;
              Snap = C;
            }
          }
        if (BestDot < CosTurn)
          continue;
        ScalarType W = (A.N < (int)G.NodeW.size()) ? G.NodeW[A.N] : 0;
        ScalarType Score = BestDot - W;
        if (Score > BestScore) {
          BestScore = Score;
          Best = A.N;
          BestEnter = EE;
          BestD = Snap;
        }
      }
      if (Best < 0)
        return step;
      // back on this walk
      if (!Visited.insert(Best).second)
        return step;
      n = Best;
      P = Q;
      D = BestD;
      EnterEdge = BestEnter;
      if (!OnNode(n, D))
        return step + 1;
    }
    return Prm.MaxSteps;
  }

  // SWEEP from the seeds (see the class); Rings: band around it (rings of
  // regular arcs). Region: per node.
  void Sweep(const std::vector<int> &Seeds, const int Rings,
             std::vector<bool> &Region) const {
    Region.assign(G.NumNodes(), false);
    // walked along the frame direction d (bit d) at the node
    std::vector<unsigned char> Done(G.NumNodes(), 0);
    std::deque<std::pair<int, int>> Q;
    for (int s : Seeds) {
      if (!Usable(s))
        continue;
      Region[s] = true;
      int a, b;
      InPlaneIdx(s, a, b);
      Q.push_back(std::make_pair(s, a));
      Q.push_back(std::make_pair(s, b));
    }
    int NumWalks = 0;
    while (!Q.empty()) {
      std::pair<int, int> E = Q.front();
      Q.pop_front();
      int n = E.first, d = E.second;
      if (Done[n] & (1 << d))
        continue;
      Done[n] |= (1 << d);
      int f = Field::FrameFieldM3Graph::ElemOfNode(n);
      CoordType D0 = InPlaneDir(f, d);
      for (int s = -1; s <= 1; s += 2) {
        NumWalks++;
        Walk(n, Bary[f], D0 * (ScalarType)s,
             [&](int m, const CoordType &D) {
               Region[m] = true;
               // the axis of the walk at m
               int g = Field::FrameFieldM3Graph::ElemOfNode(m);
               int a, b;
               InPlaneIdx(m, a, b);
               int dm = (std::fabs(Geo::Dot(InPlaneDir(g, a), D)) >=
                         std::fabs(Geo::Dot(InPlaneDir(g, b), D)))
                            ? a
                            : b;
               int dp = (dm == a) ? b : a;
               // met a walk along the same axis: closed
               if (Done[m] & (1 << dm))
                 return false;
               Done[m] |= (1 << dm);
               // the other axis from here
               if (!(Done[m] & (1 << dp)))
                 Q.push_back(std::make_pair(m, dp));
               return true;
             });
      }
    }
    int NumRegion = 0;
    for (bool r : Region)
      NumRegion += r ? 1 : 0;
    // the band
    std::vector<int> Front;
    for (size_t n = 0; n < Region.size(); n++)
      if (Region[n])
        Front.push_back((int)n);
    for (int r = 0; r < Rings; r++) {
      std::vector<int> Next;
      for (int n : Front)
        for (size_t l = 0; l < G.N[n].size(); l++)
          for (const auto &A : G.N[n][l]) {
            if (!G.ArcActive(A) || !Usable(A.N) || Region[A.N])
              continue;
            Region[A.N] = true;
            Next.push_back(A.N);
          }
      Front.swap(Next);
    }
    int NumBand = 0;
    for (bool r : Region)
      NumBand += r ? 1 : 0;
    std::cout << "Sweep: " << NumWalks << " walks, " << NumRegion
              << " nodes, " << NumBand << " with the band of " << Rings
              << " rings" << std::endl;
  }

  // SWITCH CANDIDATES: the edges of the faces crossed by the walks from the
  // nodes on the faces around the singular vertices (all their in plane
  // directions), and the edges touching the singular vertices. A walk stops
  // also where it meets a walk already done along the same axis.
  // SideEdgesOnly: of the faces crossed by a walk only the edges not crossed
  // (along the walk: a switch line follows the walk, the crossed edges are
  // across it); the faces around the singular vertices all their edges.
  void SwitchCandidateEdges(const std::set<int> &SingVerts,
                            std::set<std::pair<int, int>> &Edges,
                            const bool SideEdgesOnly = false) const {
    Edges.clear();
    std::vector<unsigned char> Done(G.NumNodes(), 0);
    auto Key = [](int a, int b) {
      return std::make_pair(std::min(a, b), std::max(a, b));
    };
    auto AddEdge = [&](const std::pair<int, int> &E) { Edges.insert(E); };
    auto AddFaceEdges = [&](int f) {
      const std::vector<int> &T = Faces[f];
      for (int j = 0; j < 3; j++)
        AddEdge(Key(T[j], T[(j + 1) % 3]));
    };
    auto SharedEdge = [&](int f, int g) {
      std::vector<int> C;
      for (int a : Faces[f])
        for (int b : Faces[g])
          if (a == b)
            C.push_back(a);
      if (C.size() != 2)
        return std::make_pair(-1, -1);
      return Key(C[0], C[1]);
    };
    int NumWalks = 0;
    for (size_t f = 0; f < Faces.size(); f++) {
      bool Touch = false;
      for (int v : Faces[f])
        Touch |= (SingVerts.count(v) > 0);
      if (!Touch)
        continue;
      AddFaceEdges((int)f);
      for (int d = 0; d < 3; d++) {
        int n = Field::FrameFieldM3Graph::NodeOfElemDir((int)f, d);
        if (!Usable(n))
          continue;
        int a, b;
        InPlaneIdx(n, a, b);
        for (int c : {a, b}) {
          if (Done[n] & (1 << c))
            continue;
          Done[n] |= (1 << c);
          CoordType D0 = InPlaneDir((int)f, c);
          for (int s = -1; s <= 1; s += 2) {
            NumWalks++;
            // the faces and the crossed edges of this walk
            std::vector<int> WalkF;
            std::set<std::pair<int, int>> Crossed;
            int Prev = (int)f;
            Walk(n, Bary[f], D0 * (ScalarType)s,
                 [&](int m, const CoordType &D) {
                   int g = Field::FrameFieldM3Graph::ElemOfNode(m);
                   // AddFaceEdges(g);
                   WalkF.push_back(g);
                   std::pair<int, int> CE = SharedEdge(Prev, g);
                   if (CE.first >= 0)
                     Crossed.insert(CE);
                   Prev = g;
                   int a2, b2;
                   InPlaneIdx(m, a2, b2);
                   int dm = (std::fabs(Geo::Dot(InPlaneDir(g, a2), D)) >=
                             std::fabs(Geo::Dot(InPlaneDir(g, b2), D)))
                                ? a2
                                : b2;
                   if (Done[m] & (1 << dm))
                     return false;
                   Done[m] |= (1 << dm);
                   return true;
                 });
            for (int g : WalkF) {
              const std::vector<int> &T = Faces[g];
              for (int j = 0; j < 3; j++) {
                std::pair<int, int> E = Key(T[j], T[(j + 1) % 3]);
                if (SideEdgesOnly && (Crossed.count(E) > 0))
                  continue;
                AddEdge(E);
              }
            }
          }
        }
      }
    }
    std::cout << "Switch candidates: " << NumWalks << " walks from "
              << SingVerts.size() << " singular vertices, " << Edges.size()
              << " edges" << (SideEdgesOnly ? " (side edges of the walks)" : "")
              << std::endl;
  }

  // (old: the switch paths from the concave chains to the end of the walk
  // only; now SwitchPathsFromFeatures, also to the singularities and from
  // them)
  // // SWITCH PATHS FROM THE CONCAVE CHAINS (precomputed switch lines, taken
  // // whole or not at all by the solve): from points sampled along each
  // // concave chain (the labels of G.NodesOnConcaveE; at least MinPerChain
  // // per chain, one every StepEdges average edge lengths) the walk of the
  // // sheet leaving the chain: from the concave node along its in plane
  // // direction perpendicular to the concave edge, away from it (the
  // // oriented direction, M6), until it stops (surface, nothing continuing).
  // // The switch line is the shortest path of edges on the faces of the walk
  // // from the concave edge to a vertex of EndVerts (surface, singular) of the
  // // last face of the walk, never on a surface edge (SurfE). Paths: the edge
  // // polylines (no duplicates); PathLabel: the concave label of each
  // void ConcaveSwitchPaths(const std::set<int> &EndVerts,
  //                         const std::set<std::pair<int, int>> &SurfE,
  //                         const int MinPerChain, const ScalarType StepEdges,
  //                         std::vector<std::vector<std::pair<int, int>>> &Paths,
  //                         std::vector<int> &PathLabel) const {
  //   Paths.clear();
  //   PathLabel.clear();
  //   auto Key = [](int a, int b) {
  //     return std::make_pair(std::min(a, b), std::max(a, b));
  //   };
  //   // the average edge length (of the faces)
  //   ScalarType AvgE = 0;
  //   size_t NumE = 0;
  //   for (const std::vector<int> &T : Faces)
  //     for (int j = 0; j < 3; j++) {
  //       AvgE += (VertPos[T[j]] - VertPos[T[(j + 1) % 3]]).Norm();
  //       NumE++;
  //     }
  //   AvgE = (NumE > 0) ? AvgE / NumE : 1;
  //   // the concave edge of a concave node: the exit label of its face
  //   auto ConcEdge = [&](int n, std::pair<int, int> &E) {
  //     int f = Field::FrameFieldM3Graph::ElemOfNode(n);
  //     const std::vector<int> &T = Faces[f];
  //     for (int k = 0; k < 3; k++)
  //       if (G.IsExitLabel(n, k)) {
  //         E = Key(T[k], T[(k + 1) % 3]);
  //         return true;
  //       }
  //     return false;
  //   };
  //   // the concave nodes by label
  //   std::map<int, std::vector<int>> ByLabel;
  //   for (size_t i = 0; i < G.NodesOnConcaveE.size(); i++)
  //     if (i < G.NodesOnConcaveELabel.size())
  //       ByLabel[G.NodesOnConcaveELabel[i]].push_back(G.NodesOnConcaveE[i]);
  //   std::set<std::vector<std::pair<int, int>>> Seen;
  //   int NumWalks = 0, NumNoEnd = 0;
  //   for (auto &BL : ByLabel) {
  //     // the chain ordered (its concave edges, from an end or anywhere if
  //     // closed) and the arc length at each vertex
  //     std::vector<std::pair<int, int>> NodeE;
  //     std::vector<int> Nodes;
  //     std::map<int, std::vector<int>> Adj;
  //     std::set<std::pair<int, int>> ChainE;
  //     for (int n : BL.second) {
  //       std::pair<int, int> E;
  //       if (!ConcEdge(n, E) || !Usable(n))
  //         continue;
  //       Nodes.push_back(n);
  //       NodeE.push_back(E);
  //       if (ChainE.insert(E).second) {
  //         Adj[E.first].push_back(E.second);
  //         Adj[E.second].push_back(E.first);
  //       }
  //     }
  //     if (Nodes.empty())
  //       continue;
  //     std::set<int> ChainV;
  //     for (auto &E : ChainE) {
  //       ChainV.insert(E.first);
  //       ChainV.insert(E.second);
  //     }
  //     std::map<int, ScalarType> S;
  //     ScalarType Len = 0;
  //     {
  //       int Start = Adj.begin()->first;
  //       for (auto &A : Adj)
  //         if (A.second.size() == 1) {
  //           Start = A.first;
  //           break;
  //         }
  //       // (the components one after the other)
  //       std::set<int> Vis;
  //       std::vector<int> Order;
  //       for (int s0 = Start;;) {
  //         std::vector<int> Stack(1, s0);
  //         while (!Stack.empty()) {
  //           int v = Stack.back();
  //           Stack.pop_back();
  //           if (!Vis.insert(v).second)
  //             continue;
  //           if (!Order.empty() && (S.count(v) == 0)) {
  //             // (the length from the closest visited neighbour)
  //             ScalarType Best = -1;
  //             for (int w : Adj[v])
  //               if (S.count(w) > 0) {
  //                 Best = S[w] + (VertPos[v] - VertPos[w]).Norm();
  //                 break;
  //               }
  //             S[v] = (Best >= 0) ? Best : Len;
  //           } else if (S.count(v) == 0)
  //             S[v] = Len;
  //           Len = std::max(Len, S[v]);
  //           Order.push_back(v);
  //           for (int w : Adj[v])
  //             if (Vis.count(w) == 0)
  //               Stack.push_back(w);
  //         }
  //         int Next = -1;
  //         for (auto &A : Adj)
  //           if (Vis.count(A.first) == 0) {
  //             Next = A.first;
  //             break;
  //           }
  //         if (Next < 0)
  //           break;
  //         s0 = Next;
  //       }
  //     }
  //     // the samples: K regular positions along the chain, the closest
  //     // concave node to each (both sides of the edge when there)
  //     int K = std::max(MinPerChain,
  //                      (int)std::ceil(Len / std::max(StepEdges * AvgE,
  //                                                    (ScalarType)1e-12)));
  //     std::set<int> Chosen;
  //     for (int i = 0; i < K; i++) {
  //       ScalarType Target = (Len * (i + (ScalarType)0.5)) / K;
  //       ScalarType BestD = std::numeric_limits<ScalarType>::max();
  //       std::pair<int, int> BestE(-1, -1);
  //       for (size_t j = 0; j < Nodes.size(); j++) {
  //         ScalarType Sj = (S[NodeE[j].first] + S[NodeE[j].second]) / 2;
  //         ScalarType Dj = std::fabs(Sj - Target);
  //         if (Dj < BestD) {
  //           BestD = Dj;
  //           BestE = NodeE[j];
  //         }
  //       }
  //       for (size_t j = 0; j < Nodes.size(); j++)
  //         if (NodeE[j] == BestE)
  //           Chosen.insert(Nodes[j]);
  //     }
  //     // the walk and the line from each chosen node
  //     for (int n : Chosen) {
  //       int f = Field::FrameFieldM3Graph::ElemOfNode(n);
  //       std::pair<int, int> CE;
  //       ConcEdge(n, CE);
  //       CoordType Ed = VertPos[CE.second] - VertPos[CE.first];
  //       Ed.Normalize();
  //       CoordType Mid = (VertPos[CE.first] + VertPos[CE.second]) *
  //                       (ScalarType)0.5;
  //       int a, b;
  //       InPlaneIdx(n, a, b);
  //       int c = (std::fabs(Geo::Dot(InPlaneDir(f, a), Ed)) <=
  //                std::fabs(Geo::Dot(InPlaneDir(f, b), Ed)))
  //                   ? a
  //                   : b;
  //       CoordType D0 = InPlaneDir(f, c);
  //       // away from the concave edge (into the volume)
  //       if (Geo::Dot(D0, Bary[f] - Mid) < 0)
  //         D0 = D0 * (ScalarType)-1;
  //       NumWalks++;
  //       std::vector<int> WalkF(1, f);
  //       Walk(n, Bary[f], D0, [&](int m, const CoordType &) {
  //         WalkF.push_back(Field::FrameFieldM3Graph::ElemOfNode(m));
  //         return true;
  //       });
  //       // the edges of the faces of the walk (not on the surface)
  //       std::map<int, std::vector<std::pair<int, ScalarType>>> EAdj;
  //       std::set<std::pair<int, int>> StripE;
  //       for (int g : WalkF) {
  //         const std::vector<int> &T = Faces[g];
  //         for (int j = 0; j < 3; j++) {
  //           std::pair<int, int> E = Key(T[j], T[(j + 1) % 3]);
  //           if ((SurfE.count(E) > 0) || !StripE.insert(E).second)
  //             continue;
  //           ScalarType L = (VertPos[E.first] - VertPos[E.second]).Norm();
  //           EAdj[E.first].push_back(std::make_pair(E.second, L));
  //           EAdj[E.second].push_back(std::make_pair(E.first, L));
  //         }
  //       }
  //       // the ends: of the last face, in EndVerts, not on the chain
  //       std::set<int> Targets;
  //       for (int v : Faces[WalkF.back()])
  //         if ((EndVerts.count(v) > 0) && (ChainV.count(v) == 0))
  //           Targets.insert(v);
  //       if (Targets.empty()) {
  //         NumNoEnd++;
  //         continue;
  //       }
  //       // shortest path from the two vertices of the concave edge
  //       std::map<int, ScalarType> Dist;
  //       std::map<int, int> Prev;
  //       typedef std::pair<ScalarType, int> QE;
  //       std::priority_queue<QE, std::vector<QE>, std::greater<QE>> Q;
  //       for (int v : {CE.first, CE.second}) {
  //         Dist[v] = 0;
  //         Prev[v] = -1;
  //         Q.push(QE(0, v));
  //       }
  //       int End = -1;
  //       while (!Q.empty()) {
  //         QE Top = Q.top();
  //         Q.pop();
  //         int v = Top.second;
  //         if (Top.first > Dist[v])
  //           continue;
  //         if (Targets.count(v) > 0) {
  //           End = v;
  //           break;
  //         }
  //         for (auto &W : EAdj[v]) {
  //           // (never back on the chain)
  //           if (ChainV.count(W.first) > 0)
  //             continue;
  //           ScalarType Dn = Dist[v] + W.second;
  //           if ((Dist.count(W.first) == 0) || (Dn < Dist[W.first])) {
  //             Dist[W.first] = Dn;
  //             Prev[W.first] = v;
  //             Q.push(QE(Dn, W.first));
  //           }
  //         }
  //       }
  //       if (End < 0) {
  //         NumNoEnd++;
  //         continue;
  //       }
  //       std::vector<std::pair<int, int>> Line;
  //       for (int v = End; Prev[v] >= 0; v = Prev[v])
  //         Line.push_back(Key(v, Prev[v]));
  //       if (Line.empty())
  //         continue;
  //       std::vector<std::pair<int, int>> SortedL = Line;
  //       std::sort(SortedL.begin(), SortedL.end());
  //       if (!Seen.insert(SortedL).second)
  //         continue;
  //       Paths.push_back(Line);
  //       PathLabel.push_back(BL.first);
  //     }
  //   }
  //   std::cout << "Switch paths from the concave chains: " << Paths.size()
  //             << " paths (" << NumWalks << " walks from " << ByLabel.size()
  //             << " concave labels, " << NumNoEnd << " without an end)"
  //             << std::endl;
  // }

  // (helper) SAMPLES ALONG A CURVE (its edges, open or closed, one or more
  // components): K regular positions by arc length (at least MinPer, one
  // every Step average edge lengths AvgE), the closest edge to each
  std::set<std::pair<int, int>>
  SampleCurve(const std::set<std::pair<int, int>> &CurveE, const int MinPer,
              const ScalarType Step, const ScalarType AvgE) const {
    std::set<std::pair<int, int>> Chosen;
    if (CurveE.empty())
      return Chosen;
    std::map<int, std::vector<int>> Adj;
    for (auto &E : CurveE) {
      Adj[E.first].push_back(E.second);
      Adj[E.second].push_back(E.first);
    }
    // the arc length at each vertex (depth first from an end, the
    // components one after the other)
    std::map<int, ScalarType> S;
    ScalarType Len = 0;
    std::set<int> Vis;
    while (Vis.size() < Adj.size()) {
      int Start = -1;
      for (auto &A : Adj)
        if ((Vis.count(A.first) == 0) && (A.second.size() == 1)) {
          Start = A.first;
          break;
        }
      if (Start < 0)
        for (auto &A : Adj)
          if (Vis.count(A.first) == 0) {
            Start = A.first;
            break;
          }
      std::vector<std::pair<int, int>> Stack(1, std::make_pair(Start, -1));
      while (!Stack.empty()) {
        int v = Stack.back().first, From = Stack.back().second;
        Stack.pop_back();
        if (!Vis.insert(v).second)
          continue;
        S[v] = (From < 0) ? Len : S[From] + (VertPos[v] - VertPos[From]).Norm();
        Len = std::max(Len, S[v]);
        for (int w : Adj[v])
          if (Vis.count(w) == 0)
            Stack.push_back(std::make_pair(w, v));
      }
    }
    const int K = std::max(
        MinPer, (int)std::ceil(Len / std::max(Step * AvgE, (ScalarType)1e-12)));
    for (int i = 0; i < K; i++) {
      ScalarType Target = (Len * (i + (ScalarType)0.5)) / K;
      ScalarType BestD = std::numeric_limits<ScalarType>::max();
      std::pair<int, int> BestE(-1, -1);
      for (auto &E : CurveE) {
        ScalarType Dj = std::fabs((S[E.first] + S[E.second]) / 2 - Target);
        if (Dj < BestD) {
          BestD = Dj;
          BestE = E;
        }
      }
      if (BestE.first >= 0)
        Chosen.insert(BestE);
    }
    return Chosen;
  }

  // (helper) THE SWITCH LINES OF ONE WALK: from node n leaving the edge CE
  // (concave or singular) along its in plane direction most perpendicular
  // to CE, away from it; on the edges of the faces of the walk (not on the
  // surface, SurfE; never through AvoidV, the own curve) the shortest
  // paths from CE to: a vertex of LastEnds on the last face of the walk
  // (surface, singular) and the closest vertex of MidEnds (singular) met
  // on the faces of the walk. Lines: the edge polylines found (0, 1 or 2)
  void LinesOfWalk(const int n, const std::pair<int, int> &CE,
                   const std::set<int> &LastEnds, const std::set<int> &MidEnds,
                   const std::set<int> &AvoidV,
                   const std::set<std::pair<int, int>> &SurfE,
                   std::vector<std::vector<std::pair<int, int>>> &Lines) const {
    auto Key = [](int a, int b) {
      return std::make_pair(std::min(a, b), std::max(a, b));
    };
    const int f = Field::FrameFieldM3Graph::ElemOfNode(n);
    CoordType Ed = VertPos[CE.second] - VertPos[CE.first];
    Ed.Normalize();
    CoordType Mid = (VertPos[CE.first] + VertPos[CE.second]) * (ScalarType)0.5;
    int a, b;
    InPlaneIdx(n, a, b);
    int c = (std::fabs(Geo::Dot(InPlaneDir(f, a), Ed)) <=
             std::fabs(Geo::Dot(InPlaneDir(f, b), Ed)))
                ? a
                : b;
    CoordType D0 = InPlaneDir(f, c);
    // away from the edge (oriented, M6)
    if (Geo::Dot(D0, Bary[f] - Mid) < 0)
      D0 = D0 * (ScalarType)-1;
    std::vector<int> WalkF(1, f);
    Walk(n, Bary[f], D0, [&](int m, const CoordType &) {
      WalkF.push_back(Field::FrameFieldM3Graph::ElemOfNode(m));
      return true;
    });
    // the edges of the faces of the walk (not on the surface)
    std::map<int, std::vector<std::pair<int, ScalarType>>> EAdj;
    std::set<std::pair<int, int>> StripE;
    std::set<int> StripV;
    for (int g : WalkF) {
      const std::vector<int> &T = Faces[g];
      for (int j = 0; j < 3; j++) {
        StripV.insert(T[j]);
        std::pair<int, int> E = Key(T[j], T[(j + 1) % 3]);
        if ((SurfE.count(E) > 0) || !StripE.insert(E).second)
          continue;
        ScalarType L = (VertPos[E.first] - VertPos[E.second]).Norm();
        EAdj[E.first].push_back(std::make_pair(E.second, L));
        EAdj[E.second].push_back(std::make_pair(E.first, L));
      }
    }
    // shortest paths from the two vertices of CE (all the strip)
    std::map<int, ScalarType> Dist;
    std::map<int, int> Prev;
    typedef std::pair<ScalarType, int> QE;
    std::priority_queue<QE, std::vector<QE>, std::greater<QE>> Q;
    for (int v : {CE.first, CE.second}) {
      Dist[v] = 0;
      Prev[v] = -1;
      Q.push(QE(0, v));
    }
    while (!Q.empty()) {
      QE Top = Q.top();
      Q.pop();
      int v = Top.second;
      if (Top.first > Dist[v])
        continue;
      // (an end is not crossed: the line stops there)
      if ((v != CE.first) && (v != CE.second) &&
          ((LastEnds.count(v) > 0) || (MidEnds.count(v) > 0)))
        continue;
      for (auto &W : EAdj[v]) {
        if (AvoidV.count(W.first) > 0)
          continue;
        ScalarType Dn = Dist[v] + W.second;
        if ((Dist.count(W.first) == 0) || (Dn < Dist[W.first])) {
          Dist[W.first] = Dn;
          Prev[W.first] = v;
          Q.push(QE(Dn, W.first));
        }
      }
    }
    auto Closest = [&](const std::set<int> &Cand) {
      int Best = -1;
      ScalarType BestD = std::numeric_limits<ScalarType>::max();
      for (int v : Cand)
        if ((Dist.count(v) > 0) && (Dist[v] > 0) && (Dist[v] < BestD)) {
          BestD = Dist[v];
          Best = v;
        }
      return Best;
    };
    auto LineTo = [&](int End) {
      std::vector<std::pair<int, int>> Line;
      for (int v = End; Prev[v] >= 0; v = Prev[v])
        Line.push_back(Key(v, Prev[v]));
      if (!Line.empty())
        Lines.push_back(Line);
    };
    // the end of the walk (last face)
    std::set<int> LastC;
    for (int v : Faces[WalkF.back()])
      if ((LastEnds.count(v) > 0) && (AvoidV.count(v) == 0))
        LastC.insert(v);
    int E1 = Closest(LastC);
    if (E1 >= 0)
      LineTo(E1);
    // the closest singular vertex met
    std::set<int> MidC;
    for (int v : StripV)
      if ((MidEnds.count(v) > 0) && (AvoidV.count(v) == 0))
        MidC.insert(v);
    int E2 = Closest(MidC);
    if ((E2 >= 0) && (E2 != E1))
      LineTo(E2);
  }

  // SWITCH PATHS FROM THE FEATURES (precomputed switch lines, taken whole
  // or not at all by the solve), from points sampled along each concave
  // chain and each singular curve (SampleCurve: at least MinPer per curve,
  // one every Step average edge lengths): the walks of the sheets leaving
  // them (LinesOfWalk: the in plane direction perpendicular to the curve,
  // away from it) and the lines along them to the surface, to the
  // singularities met and between singularities: concave -> surface,
  // concave -> singularity, singularity -> surface, singularity ->
  // singularity (of another curve). SingCurves: the singular polylines
  // (edges); SurfE: the surface edges. Paths: the edge polylines (no
  // duplicates); PathLabel: the concave label, or -1 - the singular curve
  void SwitchPathsFromFeatures(
      const std::vector<std::vector<std::pair<int, int>>> &SingCurves,
      const std::set<std::pair<int, int>> &SurfE, const int MinPer,
      const ScalarType Step,
      std::vector<std::vector<std::pair<int, int>>> &Paths,
      std::vector<int> &PathLabel,
      // the singular curve where each path ends (-1: the surface)
      std::vector<int> *PathEndCurve = nullptr) const {
    Paths.clear();
    PathLabel.clear();
    if (PathEndCurve != nullptr)
      PathEndCurve->clear();
    auto Key = [](int a, int b) {
      return std::make_pair(std::min(a, b), std::max(a, b));
    };
    ScalarType AvgE = 0;
    size_t NumE = 0;
    for (const std::vector<int> &T : Faces)
      for (int j = 0; j < 3; j++) {
        AvgE += (VertPos[T[j]] - VertPos[T[(j + 1) % 3]]).Norm();
        NumE++;
      }
    AvgE = (NumE > 0) ? AvgE / NumE : 1;
    std::set<int> SurfV, SingV;
    for (auto &E : SurfE) {
      SurfV.insert(E.first);
      SurfV.insert(E.second);
    }
    for (auto &L : SingCurves)
      for (auto &E : L) {
        SingV.insert(E.first);
        SingV.insert(E.second);
      }
    std::set<int> LastEnds = SurfV;
    LastEnds.insert(SingV.begin(), SingV.end());
    // the singular curve of each singular vertex
    std::map<int, int> VertCurve;
    for (size_t c = 0; c < SingCurves.size(); c++)
      for (auto &E : SingCurves[c]) {
        VertCurve[E.first] = (int)c;
        VertCurve[E.second] = (int)c;
      }
    // the end of a line (ordered from its end, LinesOfWalk): the vertex of
    // the first edge not in the second (one edge: the singular one not of
    // the start curve)
    auto EndCurveOf = [&](const std::vector<std::pair<int, int>> &Line,
                          const int Label) {
      int Own = (Label < 0) ? (-1 - Label) : -1;
      std::vector<int> Cand;
      if (Line.size() > 1) {
        for (int v : {Line[0].first, Line[0].second})
          if ((v != Line[1].first) && (v != Line[1].second))
            Cand.push_back(v);
      } else {
        Cand.push_back(Line[0].first);
        Cand.push_back(Line[0].second);
      }
      for (int v : Cand) {
        auto It = VertCurve.find(v);
        if ((It != VertCurve.end()) && ((Line.size() > 1) || (It->second != Own)))
          return It->second;
      }
      return -1;
    };
    std::set<std::vector<std::pair<int, int>>> Seen;
    int NumWalks = 0, NumConc = 0, NumSing = 0;
    auto AddLines = [&](std::vector<std::vector<std::pair<int, int>>> &Lines,
                        const int Label, int &Count) {
      for (auto &Line : Lines) {
        std::vector<std::pair<int, int>> SortedL = Line;
        std::sort(SortedL.begin(), SortedL.end());
        if (!Seen.insert(SortedL).second)
          continue;
        Paths.push_back(Line);
        PathLabel.push_back(Label);
        if (PathEndCurve != nullptr)
          PathEndCurve->push_back(EndCurveOf(Line, Label));
        Count++;
      }
    };
    // FROM THE CONCAVE CHAINS (the concave nodes by label, their concave
    // edge: the exit label of their face)
    std::map<int, std::vector<std::pair<int, std::pair<int, int>>>> ByLabel;
    for (size_t i = 0; i < G.NodesOnConcaveE.size(); i++) {
      if (i >= G.NodesOnConcaveELabel.size())
        continue;
      int n = G.NodesOnConcaveE[i];
      if (!Usable(n))
        continue;
      const std::vector<int> &T = Faces[Field::FrameFieldM3Graph::ElemOfNode(n)];
      for (int k = 0; k < 3; k++)
        if (G.IsExitLabel(n, k)) {
          ByLabel[G.NodesOnConcaveELabel[i]].push_back(
              std::make_pair(n, Key(T[k], T[(k + 1) % 3])));
          break;
        }
    }
    // (ONLY FROM THE SINGULAR CURVES: the paths from the concave chains not
    // made, a foil matching a concave feature does not switch along it;
    // FromConcave true to have them again)
    const bool FromConcave = false;
    for (auto &BL : ByLabel) {
      if (!FromConcave)
        break;
      std::set<std::pair<int, int>> ChainE;
      std::set<int> ChainV;
      for (auto &NE : BL.second) {
        ChainE.insert(NE.second);
        ChainV.insert(NE.second.first);
        ChainV.insert(NE.second.second);
      }
      std::set<std::pair<int, int>> Chosen =
          SampleCurve(ChainE, MinPer, Step, AvgE);
      for (auto &NE : BL.second) {
        if (Chosen.count(NE.second) == 0)
          continue;
        NumWalks++;
        std::vector<std::vector<std::pair<int, int>>> Lines;
        LinesOfWalk(NE.first, NE.second, LastEnds, SingV, ChainV, SurfE,
                    Lines);
        AddLines(Lines, BL.first, NumConc);
      }
    }
    // FROM THE SINGULAR CURVES (the nodes of the faces around a sampled
    // singular edge, walking perpendicular to it)
    std::map<std::pair<int, int>, std::vector<int>> EF;
    for (size_t f = 0; f < Faces.size(); f++)
      for (int j = 0; j < 3; j++)
        EF[Key(Faces[f][j], Faces[f][(j + 1) % 3])].push_back((int)f);
    for (size_t c = 0; c < SingCurves.size(); c++) {
      std::set<std::pair<int, int>> CurveE;
      std::set<int> CurveV;
      for (auto &E : SingCurves[c]) {
        CurveE.insert(Key(E.first, E.second));
        CurveV.insert(E.first);
        CurveV.insert(E.second);
      }
      std::set<std::pair<int, int>> Chosen =
          SampleCurve(CurveE, MinPer, Step, AvgE);
      for (auto &E : Chosen) {
        auto It = EF.find(E);
        if (It == EF.end())
          continue;
        for (int f : It->second)
          for (int d = 0; d < 3; d++) {
            int n = Field::FrameFieldM3Graph::NodeOfElemDir(f, d);
            if (!Usable(n))
              continue;
            NumWalks++;
            std::vector<std::vector<std::pair<int, int>>> Lines;
            LinesOfWalk(n, E, LastEnds, SingV, CurveV, SurfE, Lines);
            AddLines(Lines, -1 - (int)c, NumSing);
          }
      }
    }
    std::cout << "Switch paths: " << Paths.size() << " (" << NumConc
              << " from " << ByLabel.size() << " concave labels, " << NumSing
              << " from " << SingCurves.size() << " singular curves; "
              << NumWalks << " walks)" << std::endl;
  }

  // MEASURE (debug): how far the switches of a solution (pairs of nodes,
  // UsedNodePairs) are from the switch candidates of the walks from the
  // singular vertices (SwitchCandidateEdges): distance in rings of vertices
  // (on the edges of the faces) of each used switch edge from the
  // candidate edges, and how many edges a tube of r rings around the
  // candidates would keep. Solve with the switch arcs everywhere (not From
  // Singularities) to see if the walks would have been enough
  void MeasureSwitchDistance(const std::set<int> &SingVerts,
                             const std::set<std::pair<int, int>> &UsedNodePairs,
                             const int MaxR = 5) const {
    std::set<std::pair<int, int>> CandE;
    SwitchCandidateEdges(SingVerts, CandE);
    // vertex adjacency and all the edges (of the faces)
    std::vector<std::vector<int>> Adj(VertPos.size());
    std::set<std::pair<int, int>> AllE;
    for (const std::vector<int> &T : Faces)
      for (int j = 0; j < 3; j++) {
        int a = T[j], b = T[(j + 1) % 3];
        std::pair<int, int> E(std::min(a, b), std::max(a, b));
        if (AllE.insert(E).second) {
          Adj[a].push_back(b);
          Adj[b].push_back(a);
        }
      }
    // rings from a set of vertices (BFS, up to MaxR + 1)
    auto Rings = [&](const std::set<int> &Src) {
      std::vector<int> D(VertPos.size(), MaxR + 1);
      std::deque<int> Q;
      for (int v : Src) {
        D[v] = 0;
        Q.push_back(v);
      }
      while (!Q.empty()) {
        int v = Q.front();
        Q.pop_front();
        if (D[v] >= MaxR + 1)
          continue;
        for (int w : Adj[v])
          if (D[w] > D[v] + 1) {
            D[w] = D[v] + 1;
            Q.push_back(w);
          }
      }
      return D;
    };
    std::set<int> CandV;
    for (auto &E : CandE) {
      CandV.insert(E.first);
      CandV.insert(E.second);
    }
    std::vector<int> DC = Rings(CandV);
    std::vector<int> DS = Rings(SingVerts);
    // the used switch edges
    std::set<std::pair<int, int>> UsedE;
    for (auto &P : UsedNodePairs) {
      const std::vector<int> &F0 =
          Faces[Field::FrameFieldM3Graph::ElemOfNode(P.first)];
      const std::vector<int> &F1 =
          Faces[Field::FrameFieldM3Graph::ElemOfNode(P.second)];
      std::vector<int> C;
      for (int a : F0)
        for (int b : F1)
          if (a == b)
            C.push_back(a);
      if (C.size() == 2)
        UsedE.insert(std::make_pair(std::min(C[0], C[1]), std::max(C[0], C[1])));
    }
    // edge distance: the farther of its two vertices
    std::vector<int> HistC(MaxR + 2, 0), HistS(MaxR + 2, 0);
    int InCand = 0;
    for (auto &E : UsedE) {
      if (CandE.count(E) > 0)
        InCand++;
      HistC[std::max(DC[E.first], DC[E.second])]++;
      HistS[std::max(DS[E.first], DS[E.second])]++;
    }
    std::cout << "** SWITCHES vs SINGULAR WALKS: " << UsedE.size()
              << " used switch edges, " << InCand
              << " on the candidate edges (" << CandE.size() << " of "
              << AllE.size() << " edges)" << std::endl;
    std::cout << "   rings  used(from walks)  used(from sing verts)  "
                 "edges in the tube of the walks"
              << std::endl;
    for (int r = 0; r <= MaxR + 1; r++) {
      int Tube = 0;
      for (auto &E : AllE)
        if (std::max(DC[E.first], DC[E.second]) <= r)
          Tube++;
      std::cout << "   " << ((r <= MaxR) ? std::to_string(r) : std::string(">" + std::to_string(MaxR)))
                << "      " << HistC[r] << "      " << HistS[r] << "      "
                << ((r <= MaxR) ? std::to_string(Tube) : std::string("-"))
                << std::endl;
    }
  }

private:
  const LabelNeighOrientedGraph<ScalarType> &G;
  const std::vector<CoordType> &VertPos;
  const std::vector<std::vector<int>> &Faces;
  const std::vector<FrameType> &FF;
  std::vector<CoordType> FN, Bary;

  // exit of the ray P + t D (in the plane of f) from the triangle f, not
  // through the edge EnterEdge: t and the edge k (vertices k, k + 1)
  bool Exit(int f, const CoordType &P, const CoordType &D, int EnterEdge,
            ScalarType &BestT, int &BestK) const {
    const std::vector<int> &T = Faces[f];
    CoordType E1 = VertPos[T[1]] - VertPos[T[0]];
    E1.Normalize();
    CoordType E2 = Geo::Cross(FN[f], E1);
    auto To2 = [&](const CoordType &Q) {
      CoordType R = Q - VertPos[T[0]];
      return std::array<ScalarType, 2>{Geo::Dot(R, E1), Geo::Dot(R, E2)};
    };
    std::array<ScalarType, 2> p = To2(P);
    std::array<ScalarType, 2> d = {Geo::Dot(D, E1), Geo::Dot(D, E2)};
    BestT = std::numeric_limits<ScalarType>::max();
    BestK = -1;
    for (int k = 0; k < 3; k++) {
      if (k == EnterEdge)
        continue;
      std::array<ScalarType, 2> a = To2(VertPos[T[k]]),
                                b = To2(VertPos[T[(k + 1) % 3]]);
      std::array<ScalarType, 2> e = {b[0] - a[0], b[1] - a[1]};
      ScalarType Den = d[0] * e[1] - d[1] * e[0];
      if (std::fabs(Den) < (ScalarType)1e-12)
        continue;
      std::array<ScalarType, 2> w = {a[0] - p[0], a[1] - p[1]};
      ScalarType t = (w[0] * e[1] - w[1] * e[0]) / Den;
      ScalarType s = (w[0] * d[1] - w[1] * d[0]) / Den;
      if ((t > (ScalarType)1e-9) && (s >= -(ScalarType)1e-6) &&
          (s <= 1 + (ScalarType)1e-6) && (t < BestT)) {
        BestT = t;
        BestK = k;
      }
    }
    return (BestK >= 0);
  }

  // D carried from f across its edge k into g (same component along the
  // edge, the perpendicular one rotated into the plane of g, pointing into
  // g); the entry edge of g. False if g does not have the edge.
  bool Carry(int f, int k, int g, const CoordType &Q, const CoordType &D,
             CoordType &DG, int &EnterEdge) const {
    const std::vector<int> &T = Faces[f];
    int A = T[k], B = T[(k + 1) % 3];
    int Third = -1;
    EnterEdge = -1;
    for (int j = 0; j < 3; j++) {
      int a = Faces[g][j], b = Faces[g][(j + 1) % 3];
      if (((a == A) && (b == B)) || ((a == B) && (b == A)))
        EnterEdge = j;
      if ((Faces[g][j] != A) && (Faces[g][j] != B))
        Third = Faces[g][j];
    }
    if ((EnterEdge < 0) || (Third < 0))
      return false;
    CoordType Ed = VertPos[B] - VertPos[A];
    Ed.Normalize();
    ScalarType DA = Geo::Dot(D, Ed);
    CoordType PerpG = Geo::Cross(FN[g], Ed);
    if (Geo::Dot(PerpG, VertPos[Third] - Q) < 0)
      PerpG = PerpG * (ScalarType)-1;
    ScalarType DP = std::sqrt(std::max((ScalarType)0, 1 - DA * DA));
    DG = Ed * DA + PerpG * DP;
    DG.Normalize();
    return true;
  }
};

} // namespace Geo

#endif
