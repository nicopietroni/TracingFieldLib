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

// ITERATIVE OPTIMIZATION of a sheet solution (e.g. the SAT one): greedy
// local topological moves that reduce the energy, the best first, until a
// local minimum. The moves are the ones of FoilUntangle (PlanMove /
// ApplyMove: a vertex of a sheet pushed off to one side of its star).

#ifndef FRAME_FIELD_GRAPH_SHEET_ITERATIVE_OPTIMIZER_M3
#define FRAME_FIELD_GRAPH_SHEET_ITERATIVE_OPTIMIZER_M3

#include <foil_untangle.h>
#include <field_graph/label_graph.h>
#include <algorithm>
#include <array>
#include <functional>
#include <iostream>
#include <map>
#include <queue>
#include <set>
#include <tuple>
#include <vector>

template <class ScalarType> class SheetIterativeOptimizerM3 {
public:
  typedef FoilUntangle<ScalarType> FU;
  typedef typename FU::MeshRefs MeshRefs;
  typedef typename FU::EdgeType EdgeType;

  // SHEETS OF A SOLUTION: each connected component (through the active
  // arcs) of the selected nodes, FoilOfNode its index (1, 2, ...; 0 not
  // selected). Returns the number of sheets
  static int SheetsOf(const Geo::LabelNeighOrientedGraph<ScalarType> &G,
                      const std::vector<bool> &Sol,
                      std::vector<int> &FoilOfNode) {
    FoilOfNode.assign(Sol.size(), 0);
    int NumSheets = 0;
    for (size_t i = 0; i < Sol.size(); i++) {
      if (!Sol[i] || (FoilOfNode[i] > 0))
        continue;
      NumSheets++;
      std::vector<int> Stack(1, (int)i);
      FoilOfNode[i] = NumSheets;
      while (!Stack.empty()) {
        int n = Stack.back();
        Stack.pop_back();
        std::vector<int> Neigh;
        G.ActiveNeigh(n, Neigh);
        for (int m : Neigh)
          if (Sol[m] && (FoilOfNode[m] == 0)) {
            FoilOfNode[m] = NumSheets;
            Stack.push_back(m);
          }
      }
    }
    return NumSheets;
  }

  // (OLD Minimize: only the vertex moves, replaced below)
  // TETRA FLIP (planned, nothing changed): the faces of the foil K in the
  // tetra t (Fan, 1 to 3 of them) replaced by its other faces (Cap): the
  // sheet pushed across one tetra (3 faces -> the missing one, 2 -> the
  // other 2, 1 -> the other 3). TetF: the faces of t (-1 on the surface:
  // never in a cap). The directions of the cap carried from a fan face
  // (in a tetra every two faces share an edge). Not possible: a face of
  // another foil in t, a cap on the surface, no fan or no cap, a new
  // crossing (an edge of the cap, not of the fan, on a face of another foil)
  static bool PlanTetFlip(const int K, const int t,
                          const std::array<int, 4> &TetF,
                          const std::map<int, std::pair<int, int>> &FaceTask,
                          const typename FU::VertFoilFaces &VF,
                          const MeshRefs &M, typename FU::MoveRec &R) {
    R = typename FU::MoveRec();
    R.K = K;
    R.S = M.Tetra[t];
    std::vector<int> Fan, Cap;
    for (int g : TetF) {
      auto It = (g >= 0) ? FaceTask.find(g) : FaceTask.end();
      if ((g >= 0) && (It != FaceTask.end())) {
        if (It->second.first != K)
          return false;
        Fan.push_back(g);
      } else {
        if (g < 0)
          return false;
        Cap.push_back(g);
      }
    }
    if (Fan.empty() || Cap.empty())
      return false;
    // the edges of the fan
    std::set<EdgeType> FanE;
    for (int g : Fan) {
      const std::vector<int> &F = M.TetraInternalFaces[g];
      for (size_t j = 0; j < F.size(); j++) {
        int a = F[j], b = F[(j + 1) % F.size()];
        FanE.insert(EdgeType(std::min(a, b), std::max(a, b)));
      }
    }
    for (int g : Cap) {
      const std::vector<int> &F = M.TetraInternalFaces[g];
      for (size_t j = 0; j < F.size(); j++) {
        int a = F[j], b = F[(j + 1) % F.size()];
        EdgeType E(std::min(a, b), std::max(a, b));
        if (FanE.count(E) > 0)
          continue;
        auto ItA = VF.find(a);
        if (ItA == VF.end())
          continue;
        for (int h : ItA->second) {
          auto It = FaceTask.find(h);
          if ((It == FaceTask.end()) || (It->second.first == K))
            continue;
          for (int w : M.TetraInternalFaces[h])
            if (w == b)
              return false;
        }
      }
    }
    const int Ref = Fan[0];
    const int RefDir = FaceTask.at(Ref).second;
    for (int g : Fan)
      R.Fan.push_back(std::make_pair(g, FaceTask.at(g).second));
    for (int g : Cap) {
      int dg = M.FacesFrameField[g].FollowDirection(M.FacesFrameField[Ref],
                                                    RefDir) %
               3;
      R.Cap.push_back(std::make_pair(g, dg));
    }
    return true;
  }

  // FLIP OF A SET OF TETRAS (planned, nothing changed): the tetras of Tets
  // passed to the other side of the foil K: the new foil is the old one
  // XOR the border of the set (its faces in one tetra of the set only):
  // the border faces on the foil removed (Fan), the others added (Cap).
  // So a fold of the foil around the set (a fin, a dent) goes away: its two
  // layers are both on the border and both removed. Border faces on the
  // surface of the domain ignored (the foil ends there). Not possible: a
  // border face of another foil, nothing removed, a new crossing (an edge
  // of an added face, not of a removed one, on a face of another foil).
  // The directions of the added faces carried by the field from a face of
  // the foil sharing an edge with them (FollowDirection)
  static bool PlanTetSet(const int K, const std::vector<int> &Tets,
                         const std::vector<std::array<int, 4>> &TetF,
                         const std::map<int, std::pair<int, int>> &FaceTask,
                         const typename FU::VertFoilFaces &VF,
                         const MeshRefs &M, typename FU::MoveRec &R) {
    R = typename FU::MoveRec();
    R.K = K;
    if (Tets.empty())
      return false;
    std::map<int, int> Count;
    std::set<int> Verts;
    for (int t : Tets) {
      for (int g : TetF[t])
        if (g >= 0)
          Count[g]++;
      Verts.insert(M.Tetra[t].begin(), M.Tetra[t].end());
    }
    R.S.assign(Verts.begin(), Verts.end());
    std::vector<int> Fan, Cap;
    for (auto &C : Count) {
      if (C.second != 1)
        continue;
      auto It = FaceTask.find(C.first);
      if (It != FaceTask.end()) {
        if (It->second.first != K)
          return false;
        Fan.push_back(C.first);
      } else
        Cap.push_back(C.first);
    }
    if (Fan.empty())
      return false;
    std::set<int> FanS(Fan.begin(), Fan.end());
    // no new crossing
    std::set<EdgeType> FanE;
    for (int g : Fan) {
      const std::vector<int> &F = M.TetraInternalFaces[g];
      for (size_t j = 0; j < F.size(); j++) {
        int a = F[j], b = F[(j + 1) % F.size()];
        FanE.insert(EdgeType(std::min(a, b), std::max(a, b)));
      }
    }
    for (int g : Cap) {
      const std::vector<int> &F = M.TetraInternalFaces[g];
      for (size_t j = 0; j < F.size(); j++) {
        int a = F[j], b = F[(j + 1) % F.size()];
        EdgeType E(std::min(a, b), std::max(a, b));
        if (FanE.count(E) > 0)
          continue;
        auto ItA = VF.find(a);
        if (ItA == VF.end())
          continue;
        for (int h : ItA->second) {
          auto It = FaceTask.find(h);
          if ((It == FaceTask.end()) || (It->second.first == K))
            continue;
          for (int w : M.TetraInternalFaces[h])
            if (w == b)
              return false;
        }
      }
    }
    for (int g : Fan)
      R.Fan.push_back(std::make_pair(g, FaceTask.at(g).second));
    // the direction of an added face: from a face of the foil sharing an
    // edge with it (a removed one first, then one kept), else the first
    // removed face
    auto SharesEdge = [&](int g, int h) {
      int Num = 0;
      for (int w : M.TetraInternalFaces[g])
        for (int x : M.TetraInternalFaces[h])
          Num += (w == x) ? 1 : 0;
      return (Num == 2);
    };
    for (int g : Cap) {
      int Ref = -1;
      // for (int h : Fan)
      //   if (SharesEdge(g, h)) {
      //     Ref = h;
      //     break;
      //   }
      // if (Ref < 0)
      // (a face that stays first: the new face continues the sheet that is
      // kept, not the part that goes away, e.g. a fin)
        for (int w : M.TetraInternalFaces[g]) {
          auto It = VF.find(w);
          if (It == VF.end())
            continue;
          for (int h : It->second)
            if ((FaceTask.at(h).first == K) && (FanS.count(h) == 0) &&
                SharesEdge(g, h)) {
              Ref = h;
              break;
            }
          if (Ref >= 0)
            break;
        }
      if (Ref < 0)
        for (int h : Fan)
          if (SharesEdge(g, h)) {
            Ref = h;
            break;
          }
      if (Ref < 0)
        Ref = Fan[0];
      int dg = M.FacesFrameField[g].FollowDirection(M.FacesFrameField[Ref],
                                                    FaceTask.at(Ref).second) %
               3;
      R.Cap.push_back(std::make_pair(g, dg));
    }
    return true;
  }

  // GREEDY MINIMIZATION of a solution by local topological moves, each a
  // set of tetras passed to the other side of the foil (PlanTetSet: the
  // foil XOR the border of the set, so the folds go away too):
  // - VERTEX: the tetras of one side of the star of a foil vertex (the
  //   sides: the star split by the faces of the foil through the vertex);
  // - EDGE: the tetras of one side around a foil edge;
  // - SLIDE: all the tetras around an edge (v, w) from a foil vertex v off
  //   the foil: v slides to w (its fan becomes the one of w);
  // - TETRA: one tetra (3 faces -> 1, 2 -> 2, 1 -> 3).
  // The directions of the new faces carried by the field (FollowDirection).
  // GAIN of a move: the cost of the faces removed minus the cost of the
  // faces added (cost of a node: the one of the ILP, 1 + Scale * area * W^4,
  // the weights of the nodes): how much it lowers the energy. All the moves with a positive gain on ONE HEAP, the best first
  // (checked again when taken), the ones around a move done pushed again;
  // it stops when no move lowers the energy (a local minimum).
  // A move is taken only if VALID with the graph as it is (no arc added):
  // - the new nodes usable (enabled: the nodes disabled by the caller stay
  //   out; not tangent, not on the border of the domain, a surface edge
  //   only as an exit),
  // - no other foil in the way, no new crossing,
  // - every non exit label of the foil around continues on an ACTIVE arc of
  //   the same foil (the continuity of the SAT / ILP), at most two faces of
  //   the foil on an edge.
  // Locked (kept): the faces of the Hard nodes, the faces with an edge on a
  // CONCAVE edge (ConcaveE), the vertices and the edges of the concave
  // edges; with CoverGroups (the concave edge sides) these are not locked:
  // a move only has to leave every group covered. The rest of the border
  // moves on the surface. Returns the moves done (FoilOfNode updated)
  static int Minimize(std::vector<int> &FoilOfNode, const MeshRefs &M,
                      const std::vector<int> &HardNodes,
                      const ScalarType AlignWeight = 100,
                      const std::set<EdgeType> *ConcaveE = nullptr,
                      const std::vector<std::vector<int>> *CoverGroups =
                          nullptr,
                      ScalarType *CostBefore = nullptr,
                      ScalarType *CostAfter = nullptr) {
    Geo::LabelNeighOrientedGraph<ScalarType> &G = M.G;
    std::map<std::array<int, 3>, int> FaceOf;
    for (size_t f = 0; f < M.TetraInternalFaces.size(); f++) {
      const std::vector<int> &F = M.TetraInternalFaces[f];
      if (F.size() != 3)
        continue;
      std::array<int, 3> T = {F[0], F[1], F[2]};
      std::sort(T.begin(), T.end());
      FaceOf[T] = (int)f;
    }
    std::map<int, std::vector<int>> TetsOfV;
    for (size_t t = 0; t < M.Tetra.size(); t++)
      for (int v : M.Tetra[t])
        TetsOfV[v].push_back((int)t);
    // the faces of each tetra (-1 on the surface) and the tetras of a face
    std::vector<std::array<int, 4>> TetF(M.Tetra.size());
    std::map<int, std::vector<int>> FaceTets;
    for (size_t t = 0; t < M.Tetra.size(); t++)
      for (int k = 0; k < 4; k++) {
        std::array<int, 3> T;
        int jj = 0;
        for (int q = 0; q < 4; q++)
          if (q != k)
            T[jj++] = M.Tetra[t][q];
        std::sort(T.begin(), T.end());
        auto It = FaceOf.find(T);
        TetF[t][k] = (It == FaceOf.end()) ? -1 : It->second;
        if (TetF[t][k] >= 0)
          FaceTets[TetF[t][k]].push_back((int)t);
      }
    // (only the concave edges are fixed: the rest of the border moves)
    std::set<EdgeType> ConcE;
    if (ConcaveE != nullptr)
      ConcE = *ConcaveE;
    std::set<int> ConcV;
    for (auto &E : ConcE) {
      ConcV.insert(E.first);
      ConcV.insert(E.second);
    }
    std::map<int, std::pair<int, int>> FaceTask;
    FU::FoilFaces(FoilOfNode, FaceTask);
    typename FU::VertFoilFaces VF;
    for (auto &FT : FaceTask)
      for (int w : M.TetraInternalFaces[FT.first])
        VF[w].insert(FT.first);
    // locked faces
    std::set<int> Locked;
    for (int n : HardNodes)
      if (n >= 0)
        Locked.insert(Field::FrameFieldM3Graph::ElemOfNode(n));
    // COVER GROUPS given (the concave edge sides: one node of each group in
    // the solution): a move must leave every group it touches covered; the
    // concave borders can move (rotate around their edge). Otherwise the
    // faces on a concave edge are locked
    const bool UseCover = (CoverGroups != nullptr) && !CoverGroups->empty();
    std::map<int, std::vector<int>> GroupsOfNode;
    if (UseCover) {
      for (size_t g = 0; g < CoverGroups->size(); g++)
        for (int n : (*CoverGroups)[g])
          GroupsOfNode[n].push_back((int)g);
      ConcV.clear();
      ConcE.clear();
    }
    for (auto &FT : FaceTask) {
      if (UseCover)
        break;
      const std::vector<int> &F = M.TetraInternalFaces[FT.first];
      for (size_t j = 0; j < F.size(); j++) {
        int a = F[j], b = F[(j + 1) % F.size()];
        if (ConcE.count(EdgeType(std::min(a, b), std::max(a, b))) > 0)
          Locked.insert(FT.first);
      }
    }
    // the groups touched by the removed nodes still covered (move applied)
    auto Covered = [&](const typename FU::MoveRec &R) {
      if (!UseCover)
        return true;
      for (auto &FD : R.Fan) {
        int n = Field::FrameFieldM3Graph::NodeOfElemDir(FD.first, FD.second);
        auto It = GroupsOfNode.find(n);
        if (It == GroupsOfNode.end())
          continue;
        for (int g : It->second) {
          bool Cov = false;
          for (int m : (*CoverGroups)[g])
            Cov |= (m < (int)FoilOfNode.size()) && (FoilOfNode[m] > 0);
          if (!Cov)
            return false;
        }
      }
      return true;
    };
    // auto NodeCost = [&](int n) {
    //   ScalarType AreaW = 1;
    //   if (G.NodeAreaW.size() == G.NumNodes())
    //     AreaW = G.NodeAreaW[n];
    //   ScalarType W = G.NodeW[n];
    //   return AreaW * (1 + AlignWeight * W * W * W * W);
    // };
    // THE ENERGY OF THE ILP (SheetSolveILPM3, FaceOBJ, after
    // RescaleObjFunctions): each face 1 + Scale * Area * W^4, Scale = 1000 /
    // the largest Area * W^4 (of the enabled nodes; at least 1 as the
    // constraint coefficients): the greedy lowers the same energy
    // (AlignWeight > 0 overrides the 1000)
    ScalarType MaxAW4 = 1;
    for (size_t n = 0; n < G.NumNodes(); n++) {
      if (!G.IsEnabled(n))
        continue;
      ScalarType AreaW = (G.NodeAreaW.size() == G.NumNodes()) ? G.NodeAreaW[n]
                                                              : (ScalarType)1;
      ScalarType W = G.NodeW[n];
      MaxAW4 = std::max(MaxAW4, AreaW * W * W * W * W);
    }
    const ScalarType Scale =
        ((AlignWeight > 0) ? AlignWeight : (ScalarType)1000) / MaxAW4;
    auto NodeCost = [&](int n) {
      ScalarType AreaW = 1;
      if (G.NodeAreaW.size() == G.NumNodes())
        AreaW = G.NodeAreaW[n];
      ScalarType W = G.NodeW[n];
      return 1 + Scale * AreaW * W * W * W * W;
    };
    auto CostOf = [&](const std::vector<std::pair<int, int>> &FD) {
      ScalarType C = 0;
      for (auto &P : FD)
        C += NodeCost(Field::FrameFieldM3Graph::NodeOfElemDir(P.first,
                                                               P.second));
      return C;
    };
    auto Usable = [&](int n) { return UsableNode(G, n); };
    // the tetras around a simplex (all its vertices)
    auto TetsOf = [&](const std::vector<int> &S) {
      std::vector<int> T;
      for (int t : TetsOfV[S[0]]) {
        bool All = true;
        for (int x : S)
          if (std::find(M.Tetra[t].begin(), M.Tetra[t].end(), x) ==
              M.Tetra[t].end())
            All = false;
        if (All)
          T.push_back(t);
      }
      return T;
    };
    // broken labels / overfull edges of the foil K at the faces through the
    // vertices AV
    auto Broken = [&](int K, const std::set<int> &AV) {
      int N = 0;
      std::set<int> Faces;
      for (int w : AV) {
        auto It = VF.find(w);
        if (It == VF.end())
          continue;
        for (int f : It->second)
          if (FaceTask[f].first == K)
            Faces.insert(f);
      }
      std::map<EdgeType, int> EdgeCount;
      for (int f : Faces) {
        int n = Field::FrameFieldM3Graph::NodeOfElemDir(f, FaceTask[f].second);
        for (size_t l = 0; l < 3; l++) {
          if (G.IsExitLabel(n, l))
            continue;
          std::vector<int> Neigh;
          G.ActiveNeigh(n, l, Neigh);
          bool Cont = false;
          for (int m : Neigh)
            Cont |= (m < (int)FoilOfNode.size()) && (FoilOfNode[m] == K);
          N += Cont ? 0 : 1;
        }
        const std::vector<int> &F = M.TetraInternalFaces[f];
        for (size_t j = 0; j < F.size(); j++) {
          int a = F[j], b = F[(j + 1) % F.size()];
          EdgeCount[EdgeType(std::min(a, b), std::max(a, b))]++;
        }
      }
      for (auto &EC : EdgeCount)
        N += (EC.second > 2) ? 1 : 0;
      return N;
    };
    // the gain of a planned move (applied and undone): false if not valid
    // or not lowering the energy
    // DIAGNOSTIC: why the candidate moves are not taken (counted at the
    // last evaluation of the run: locked, a new node not usable, energy not
    // lowered, labels broken); the best gain lost for each reason
    int NumRej[4] = {0, 0, 0, 0};
    ScalarType BestLost[4] = {0, 0, 0, 0};
    // THE DIRECTIONS OF THE NEW FACES chosen, not only carried: the move
    // applied, each new face gets the direction (of its 3) whose node is
    // usable and continues best on the active arcs of the foil around (its
    // labels continued or exits), the carried one at a tie, then the
    // cheapest; two passes (the new faces see each other); undone. The
    // field transport can be wrong near the singular lines or at a fold.
    // False if a new face has no usable direction
    auto Relabel = [&](typename FU::MoveRec &R) {
      const int K = R.K;
      FU::ApplyMove(R, false, FoilOfNode, FaceTask, VF, M);
      auto Score = [&](int n) {
        int Sc = 0;
        for (size_t l = 0; l < 3; l++) {
          if (G.IsExitLabel(n, l)) {
            Sc++;
            continue;
          }
          std::vector<int> Neigh;
          G.ActiveNeigh(n, l, Neigh);
          for (int m : Neigh)
            if ((m < (int)FoilOfNode.size()) && (FoilOfNode[m] == K)) {
              Sc++;
              break;
            }
        }
        return Sc;
      };
      bool Ok = true;
      for (int Pass = 0; Pass < 2; Pass++)
        for (auto &FD : R.Cap) {
          const int g = FD.first;
          const int Cur = FD.second;
          int Best = -1, BestSc = -1;
          ScalarType BestC = 0;
          for (int d = 0; d < 3; d++) {
            int n = Field::FrameFieldM3Graph::NodeOfElemDir(g, d);
            if (!Usable(n))
              continue;
            int Sc = Score(n);
            ScalarType C = NodeCost(n);
            bool Better = (Best < 0) || (Sc > BestSc) ||
                          ((Sc == BestSc) && (d == Cur) && (Best != Cur)) ||
                          ((Sc == BestSc) && (Best != Cur) && (C < BestC));
            if (Better) {
              Best = d;
              BestSc = Sc;
              BestC = C;
            }
          }
          if (Best < 0) {
            Ok = false;
            continue;
          }
          if (Best != Cur) {
            int OldN = Field::FrameFieldM3Graph::NodeOfElemDir(g, Cur);
            int NewN = Field::FrameFieldM3Graph::NodeOfElemDir(g, Best);
            if ((OldN >= 0) && (OldN < (int)FoilOfNode.size()))
              FoilOfNode[OldN] = 0;
            if ((NewN >= 0) && (NewN < (int)FoilOfNode.size()))
              FoilOfNode[NewN] = K;
            FaceTask[g] = std::make_pair(K, Best);
            FD.second = Best;
          }
        }
      FU::ApplyMove(R, true, FoilOfNode, FaceTask, VF, M);
      return Ok;
    };
    // auto Gain = [&](const typename FU::MoveRec &R, ScalarType &Gn) {
    auto Gain = [&](typename FU::MoveRec &R, ScalarType &Gn) {
      Gn = CostOf(R.Fan) - CostOf(R.Cap);
      for (auto &FD : R.Fan)
        if (Locked.count(FD.first) > 0) {
          NumRej[0]++;
          BestLost[0] = std::max(BestLost[0], Gn);
          return false;
        }
      // the directions of the new faces (then their cost)
      if (!Relabel(R)) {
        NumRej[1]++;
        BestLost[1] = std::max(BestLost[1], Gn);
        return false;
      }
      Gn = CostOf(R.Fan) - CostOf(R.Cap);
      for (auto &FD : R.Cap)
        if (!Usable(Field::FrameFieldM3Graph::NodeOfElemDir(FD.first,
                                                            FD.second))) {
          NumRej[1]++;
          BestLost[1] = std::max(BestLost[1], Gn);
          return false;
        }
      if (Gn <= 0) {
        NumRej[2]++;
        return false;
      }
      // the faces whose labels can change: the ones through the vertices
      // of the moved faces
      std::set<int> AV;
      for (auto &FD : R.Fan)
        for (int w : M.TetraInternalFaces[FD.first])
          AV.insert(w);
      for (auto &FD : R.Cap)
        for (int w : M.TetraInternalFaces[FD.first])
          AV.insert(w);
      int Before = Broken(R.K, AV);
      FU::ApplyMove(R, false, FoilOfNode, FaceTask, VF, M);
      int After = Broken(R.K, AV);
      bool Cov = Covered(R);
      FU::ApplyMove(R, true, FoilOfNode, FaceTask, VF, M);
      if (!Cov) {
        NumRej[0]++;
        BestLost[0] = std::max(BestLost[0], Gn);
        return false;
      }
      if (After > Before) {
        NumRej[3]++;
        BestLost[3] = std::max(BestLost[3], Gn);
        return false;
      }
      return true;
    };
    // THE HEAP: (gain, kind, a, b, foil, side); kind 0 vertex (a), 1 edge
    // (a, b), 2 tetra (a)
    typedef std::tuple<ScalarType, int, int, int, int, int> Cand;
    std::priority_queue<Cand> Heap;
    // the sides of a simplex S for the foil K: the tetras around S split by
    // the faces of K containing S (union find), sorted by their first tetra
    auto SidesOf = [&](const std::vector<int> &S, int K,
                       std::vector<std::vector<int>> &Sides) {
      Sides.clear();
      std::vector<int> T = TetsOf(S);
      std::map<int, int> Loc;
      for (size_t i = 0; i < T.size(); i++)
        Loc[T[i]] = (int)i;
      std::vector<int> Par(T.size());
      for (size_t i = 0; i < Par.size(); i++)
        Par[i] = (int)i;
      std::function<int(int)> Find = [&](int x) {
        while (Par[x] != x)
          x = Par[x] = Par[Par[x]];
        return x;
      };
      for (size_t i = 0; i < T.size(); i++)
        for (int g : TetF[T[i]]) {
          if (g < 0)
            continue;
          // a face containing S, not of the foil K: joins its two tetras
          bool HasS = true;
          for (int x : S)
            if (std::find(M.TetraInternalFaces[g].begin(),
                          M.TetraInternalFaces[g].end(),
                          x) == M.TetraInternalFaces[g].end())
              HasS = false;
          if (!HasS)
            continue;
          auto It = FaceTask.find(g);
          if ((It != FaceTask.end()) && (It->second.first == K))
            continue;
          auto ItT = FaceTets.find(g);
          if (ItT == FaceTets.end())
            continue;
          for (int u : ItT->second) {
            auto L = Loc.find(u);
            if (L != Loc.end())
              Par[Find((int)i)] = Find(L->second);
          }
        }
      std::map<int, std::vector<int>> Comp;
      for (size_t i = 0; i < T.size(); i++)
        Comp[Find((int)i)].push_back(T[i]);
      if (Comp.size() < 2)
        return;
      for (auto &C : Comp)
        Sides.push_back(C.second);
      std::sort(Sides.begin(), Sides.end());
    };
    // the move of a candidate planned again (the state changes): kind 0
    // vertex (a, side), 1 edge (a, b, side), 2 tetra (a), 3 slide (a, b)
    auto Plan = [&](int Kind, int a, int b, int K, int Side,
                    typename FU::MoveRec &R) {
      if (Kind == 2)
        return PlanTetSet(K, {a}, TetF, FaceTask, VF, M, R);
      if (Kind == 3)
        return PlanTetSet(K, TetsOf({a, b}), TetF, FaceTask, VF, M, R);
      std::vector<std::vector<int>> Sides;
      if (Kind == 0)
        SidesOf({a}, K, Sides);
      else
        SidesOf({a, b}, K, Sides);
      if (Side >= (int)Sides.size())
        return false;
      return PlanTetSet(K, Sides[Side], TetF, FaceTask, VF, M, R);
    };
    auto TryPush = [&](int Kind, int a, int b, int K, int Side) {
      typename FU::MoveRec R;
      if (!Plan(Kind, a, b, K, Side, R))
        return;
      ScalarType Gn = 0;
      if (Gain(R, Gn))
        Heap.push(Cand(Gn, Kind, a, b, K, Side));
    };
    // the foils through a vertex
    auto FoilsAtV = [&](int v) {
      std::set<int> Foils;
      auto It = VF.find(v);
      if (It != VF.end())
        for (int f : It->second)
          Foils.insert(FaceTask[f].first);
      return Foils;
    };
    // the foil edges (vertex pairs) of K through v
    auto FoilNeighOf = [&](int v, int K) {
      std::set<int> N;
      auto It = VF.find(v);
      if (It != VF.end())
        for (int f : It->second)
          if (FaceTask[f].first == K)
            for (int w : M.TetraInternalFaces[f])
              if (w != v)
                N.insert(w);
      return N;
    };
    auto PushVertex = [&](int v) {
      if (ConcV.count(v) > 0)
        return;
      for (int K : FoilsAtV(v)) {
        std::vector<std::vector<int>> Sides;
        SidesOf({v}, K, Sides);
        for (int Side = 0; Side < (int)Sides.size(); Side++)
          TryPush(0, v, -1, K, Side);
        // the slides of v along its edges off the foil
        std::set<int> OnFoil = FoilNeighOf(v, K);
        std::set<int> Neigh;
        for (int t : TetsOfV[v])
          for (int w : M.Tetra[t])
            if ((w != v) && (OnFoil.count(w) == 0))
              Neigh.insert(w);
        for (int w : Neigh)
          TryPush(3, v, w, K, 0);
      }
    };
    auto PushEdge = [&](int a, int b) {
      EdgeType E(std::min(a, b), std::max(a, b));
      if (ConcE.count(E) > 0)
        return;
      // the foils with a face on the edge
      std::set<int> Foils;
      auto It = VF.find(E.first);
      if (It != VF.end())
        for (int f : It->second)
          for (int w : M.TetraInternalFaces[f])
            if (w == E.second)
              Foils.insert(FaceTask[f].first);
      for (int K : Foils) {
        std::vector<std::vector<int>> Sides;
        SidesOf({E.first, E.second}, K, Sides);
        for (int Side = 0; Side < (int)Sides.size(); Side++)
          TryPush(1, E.first, E.second, K, Side);
      }
    };
    auto PushTet = [&](int t) {
      std::set<int> Foils;
      for (int g : TetF[t]) {
        if (g < 0)
          continue;
        auto It = FaceTask.find(g);
        if (It != FaceTask.end())
          Foils.insert(It->second.first);
      }
      for (int K : Foils)
        TryPush(2, t, -1, K, 0);
    };
    // all the candidates around the vertices AV
    auto PushAround = [&](const std::set<int> &AV) {
      std::set<EdgeType> Edges;
      std::set<int> Tets;
      for (int v : AV) {
        PushVertex(v);
        auto It = VF.find(v);
        if (It == VF.end())
          continue;
        for (int f : It->second) {
          const std::vector<int> &F = M.TetraInternalFaces[f];
          for (size_t j = 0; j < F.size(); j++) {
            int a = F[j], b = F[(j + 1) % F.size()];
            Edges.insert(EdgeType(std::min(a, b), std::max(a, b)));
          }
          auto ItT = FaceTets.find(f);
          if (ItT != FaceTets.end())
            Tets.insert(ItT->second.begin(), ItT->second.end());
        }
      }
      for (auto &E : Edges)
        PushEdge(E.first, E.second);
      for (int t : Tets)
        PushTet(t);
    };
    ScalarType Cost0 = 0;
    for (auto &FT : FaceTask)
      Cost0 += NodeCost(
          Field::FrameFieldM3Graph::NodeOfElemDir(FT.first, FT.second.second));
    {
      std::set<int> AllV;
      for (auto &VFI : VF)
        if (!VFI.second.empty())
          AllV.insert(VFI.first);
      PushAround(AllV);
    }
    int NumMoves = 0;
    int NumKind[4] = {0, 0, 0, 0};
    const int MaxMoves = 20 * (int)FaceTask.size() + 100;
    while (!Heap.empty() && (NumMoves < MaxMoves)) {
      Cand C = Heap.top();
      Heap.pop();
      const int Kind = std::get<1>(C), a = std::get<2>(C), b = std::get<3>(C),
                K = std::get<4>(C), Side = std::get<5>(C);
      typename FU::MoveRec R;
      if (!Plan(Kind, a, b, K, Side, R))
        continue;
      ScalarType Gn = 0;
      if (!Gain(R, Gn))
        continue;
      // (things changed: a smaller gain goes back in the heap)
      if (Gn < std::get<0>(C) * (1 - (ScalarType)1e-9)) {
        Heap.push(Cand(Gn, Kind, a, b, K, Side));
        continue;
      }
      FU::ApplyMove(R, false, FoilOfNode, FaceTask, VF, M);
      NumMoves++;
      NumKind[Kind]++;
      // the candidates around the moved faces
      std::set<int> AV;
      for (auto &FD : R.Fan)
        for (int w : M.TetraInternalFaces[FD.first])
          AV.insert(w);
      for (auto &FD : R.Cap)
        for (int w : M.TetraInternalFaces[FD.first])
          AV.insert(w);
      PushAround(AV);
    }
    // the diagnostic of the moves left (evaluated again at the end)
    for (int r = 0; r < 4; r++) {
      NumRej[r] = 0;
      BestLost[r] = 0;
    }
    int NumPlanned = 0, NumNotPlanned = 0;
    {
      std::set<int> AllV;
      for (auto &VFI : VF)
        if (!VFI.second.empty())
          AllV.insert(VFI.first);
      // (the pushes evaluate every candidate: count them on an empty heap)
      std::priority_queue<Cand>().swap(Heap);
      PushAround(AllV);
      NumPlanned = (int)Heap.size();
      (void)NumNotPlanned;
    }
    std::cout << "   moves left: " << NumPlanned
              << " still gaining (MaxMoves reached?); rejected: " << NumRej[0]
              << " locked or uncovering (best gain " << BestLost[0] << "), " << NumRej[1]
              << " new node not usable (best gain " << BestLost[1] << "), "
              << NumRej[2] << " not lowering the energy, " << NumRej[3]
              << " labels broken (best gain " << BestLost[3] << ")"
              << std::endl;
    ScalarType Cost1 = 0;
    for (auto &FT : FaceTask)
      Cost1 += NodeCost(
          Field::FrameFieldM3Graph::NodeOfElemDir(FT.first, FT.second.second));
    std::cout << "** Greedy minimization: " << NumMoves << " moves ("
              << NumKind[0] << " vertex, " << NumKind[1] << " edge, "
              << NumKind[3] << " slide, " << NumKind[2] << " tetra), cost "
              << Cost0 << " -> " << Cost1
              << " **" << std::endl;
    if (CostBefore != nullptr)
      *CostBefore = Cost0;
    if (CostAfter != nullptr)
      *CostAfter = Cost1;
    return NumMoves;
  }

  // A NODE THE MOVES CAN ADD: enabled, not tangent, not on the border of
  // the domain, an edge on the surface only as an exit (otherwise a sheet
  // lying along the surface)
  static bool UsableNode(const Geo::LabelNeighOrientedGraph<ScalarType> &G,
                         const int n) {
    if ((n < 0) || ((size_t)n >= G.NumNodes()) || !G.IsEnabled(n))
      return false;
    if (G.NodeType(n) == Geo::TangentDomain)
      return false;
    if (G.NodeBorderF[n])
      return false;
    for (size_t l = 0; l < 3; l++)
      if (!G.IsExitLabel(n, l) && G.NodeBorderE[n][l])
        return false;
    return true;
  }

  // DIAGNOSTIC on a good solution (e.g. the ILP one): BUG or LOCALITY of
  // the greedy? (1) its nodes the moves could not add (UsableNode false):
  // if many, the greedy cannot reach it whatever the moves (rules stricter
  // than the ILP); (2) the greedy run on a copy of it: it should find
  // nothing better (moves that lower it mean the greedy accepts what the
  // ILP forbids, or the energies differ). Sol is not changed
  static void Diagnose(const std::vector<bool> &Sol, const MeshRefs &M,
                       const std::vector<int> &HardNodes,
                       const ScalarType AlignWeight,
                       const std::set<EdgeType> *ConcaveE,
                       const std::vector<std::vector<int>> *CoverGroups) {
    int NumSel = 0, NumNotUsable = 0, NumDisabled = 0, NumTangent = 0,
        NumBorderF = 0, NumBorderE = 0;
    for (size_t n = 0; n < Sol.size(); n++) {
      if (!Sol[n])
        continue;
      NumSel++;
      if (UsableNode(M.G, (int)n))
        continue;
      NumNotUsable++;
      if (!M.G.IsEnabled(n))
        NumDisabled++;
      else if (M.G.NodeType(n) == Geo::TangentDomain)
        NumTangent++;
      else if (M.G.NodeBorderF[n])
        NumBorderF++;
      else
        NumBorderE++;
    }
    std::cout << "** Greedy diagnostic on this solution: " << NumSel
              << " nodes, " << NumNotUsable << " the moves could not add ("
              << NumDisabled << " disabled, " << NumTangent << " tangent, "
              << NumBorderF << " border face, " << NumBorderE
              << " surface edge not exit) **" << std::endl;
    std::vector<int> FoilOfNode;
    SheetsOf(M.G, Sol, FoilOfNode);
    ScalarType C0 = 0, C1 = 0;
    // (the graph is not changed by the moves: no arc added)
    int NumMoves = Minimize(FoilOfNode, M, HardNodes, AlignWeight, ConcaveE,
                            CoverGroups, &C0, &C1);
    std::cout << "** Greedy diagnostic: the greedy from this solution makes "
              << NumMoves << " moves, " << C0 << " -> " << C1
              << " (0 moves expected from an optimum) **" << std::endl;
  }

  // THE ENERGY OF A SOLUTION as the ILP has it (FaceOBJ, after the rescale):
  // the sum over its nodes of 1 + Scale * Area * W^4, Scale = AlignWeight /
  // the largest Area * W^4 of the enabled nodes (at least 1). The same of
  // Minimize: to compare the greedy and the ILP on the same set
  static ScalarType Energy(const Geo::LabelNeighOrientedGraph<ScalarType> &G,
                           const std::vector<bool> &Sol,
                           const ScalarType AlignWeight = 1000) {
    auto AW4 = [&](size_t n) {
      ScalarType AreaW = (G.NodeAreaW.size() == G.NumNodes()) ? G.NodeAreaW[n]
                                                              : (ScalarType)1;
      ScalarType W = G.NodeW[n];
      return AreaW * W * W * W * W;
    };
    ScalarType MaxAW4 = 1;
    for (size_t n = 0; n < G.NumNodes(); n++)
      if (G.IsEnabled(n))
        MaxAW4 = std::max(MaxAW4, AW4(n));
    const ScalarType Scale = AlignWeight / MaxAW4;
    ScalarType E = 0;
    for (size_t n = 0; (n < Sol.size()) && (n < G.NumNodes()); n++)
      if (Sol[n])
        E += 1 + Scale * AW4(n);
    return E;
  }

  // THE SOLUTION OPTIMIZED: its sheets (SheetsOf) minimized, Sol updated.
  // Returns the moves done
  static int Optimize(std::vector<bool> &Sol, const MeshRefs &M,
                      const std::vector<int> &HardNodes,
                      const ScalarType AlignWeight = 100,
                      const std::set<EdgeType> *ConcaveE = nullptr,
                      const std::vector<std::vector<int>> *CoverGroups =
                          nullptr) {
    if (Sol.size() != M.G.NumNodes())
      return 0;
    std::vector<int> FoilOfNode;
    SheetsOf(M.G, Sol, FoilOfNode);
    int NumMoves =
        Minimize(FoilOfNode, M, HardNodes, AlignWeight, ConcaveE, CoverGroups);
    for (size_t i = 0; i < Sol.size(); i++)
      Sol[i] = (FoilOfNode[i] > 0);
    return NumMoves;
  }
};

#endif
