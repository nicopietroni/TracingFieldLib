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

#ifndef FOIL_UNTANGLE_H
#define FOIL_UNTANGLE_H

// FOIL UNTANGLE: the foils traced one set at a time (the sequence) are made
// consistent with each other, ONE FOIL AT A TIME with the others fixed. A
// foil using nodes FORBIDDEN to it is traced again with those nodes off:
// - TANGENT to another foil at the vertices of that foil (the direction of
//   the other foil carried by the frame transport): the two sheets touch at
//   a vertex / edge on the same side, or one goes on beyond the border of
//   the other (non manifold contact at the vertex; the non manifold edge is
//   allowed, it is needed to cross);
// - on the CONCAVE FACES of another set (the faces of its concave nodes,
//   its seeds): a foil never uses the faces on a concave edge of another
//   set.
// These constraints cannot be global in the ILP (they need to know which
// foil a node is in), with the others fixed they are just nodes off. The
// foil is MOVED AROUND where it is, not traced from scratch: the new one
// only in a band of Rings rings (faces by the vertices) around the old one,
// and the concave nodes the old one took are kept (hard). If the foil is
// traced again it replaces the old one, else the old one is kept (nothing
// gets worse). Rounds over all the foils until nothing changes. The trace
// itself (seeds, ILP / SAT) is given from outside (TraceFn).

#include <field_graph/graph_frame_field.h>
#include <field_graph/label_graph.h>
#include <frame_field.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iterator>
#include <cstdio>
#include <deque>
#include <queue>
#include <iostream>
#include <map>
#include <set>
#include <utility>
#include <vector>
#include <string>
#include <cstdio>

template <class ScalarType> class FoilUntangle {
public:
  typedef Field::FrameField<ScalarType> FrameType;
  typedef std::pair<int, int> EdgeType;
  typedef Geo::Point3<ScalarType> CoordType;

  struct Param {
    // max rounds over all the foils
    int Passes = 3;
    // the contact rules on (off: only the concave faces of the other sets)
    bool ForceManifold = true;
    // ARC TANGENCY (the rule, as in the sequence): the nodes linked by the
    // arcs of the graph to the nodes of the other foils (the same direction
    // around an edge: tangent along the edge) forbidden
    bool ArcTangent = true;
    // (more, off by default) VERTEX TANGENCY: the nodes tangent to the
    // other foils in the whole star of their vertices
    bool VertexTangent = false;
    // (more, off by default) POINT CONTACTS: a vertex shared with another
    // foil without a shared edge through it: the whole star of the vertex
    // forbidden to the foil
    // bool PointContacts = false;
    // (on: two foils touching at one vertex only, also orthogonal and on the
    // surface, are always solved)
    bool PointContacts = true;
    // EDGE TOUCH: an edge shared by two foils that touch along it without
    // crossing (each with two faces there, the faces of the other on the
    // same side: they touch and go back, e.g. orthogonal; or both ENDING on
    // the edge, one face each: an L): every face through the edge forbidden
    // to the foil (needs VertPos)
    bool EdgeTouch = true;
    // the positions of the vertices (the tet mesh) for the geometric tests
    // (EdgeTouch); nullptr: those rules off
    const std::vector<CoordType> *VertPos = nullptr;
    // the switch edges (M3 switches marked) of each task (task K: index
    // K - 1): carried along by the geometric moves (see MoveSwitchEdges)
    std::vector<std::set<EdgeType> *> DevOfTask;
    // the concave faces of the other sets are forbidden
    bool ReserveConcave = true;
    // the new foil only within this many rings (faces sharing a vertex)
    // around the old one: moved around, not traced again from scratch
    int Rings = 2;
    // (test) every foil traced again in the first pass, also without
    // forbidden nodes: the old foil must be found again
    bool TraceAll = false;
    // BUBBLE: the foil fixed everywhere (its nodes hard) but in a bubble
    // around its contact vertices (Rings rings of faces by the vertices),
    // where it is free (after a refinement around the contacts); off: free
    // in a band of Rings rings around the whole old foil
    bool Bubble = false;
    // GEOMETRIC MOVES (refine + untangle): before the bubbles, each point
    // contact pushed off its vertex by a local move on the refined star
    // (see GeometricMoves); the bubbles only for what is left
    // VERTICES by the topological moves, the rest (EDGES) in the bubbles
    // one foil at a time
    bool Geometric = true;
    // (geometric) the moves off the shared surface edges too
    bool EdgeMoves = false;
    // SURFACE EDGE ONCE: a surface edge (not concave) of another foil is
    // forbidden (all the nodes of the faces on it), when the surface edges
    // are given
    // (off: the same rules of the sequence, where it is off)
    bool SurfaceEdgeOnce = false;
    // (bubble) only the foils on a shared surface edge traced again (after
    // the geometric moves: the cases they leave to the solver)
    bool OnlySharedSurfE = false;
    // (geometric) after the moves, the shared surface edges left traced
    // again in the bubbles
    bool EdgeBubble = true;
  };

  // THE CONTACTS of all the foils: the foils using forbidden nodes, those
  // nodes, and the CONTACT VERTICES (vertices of the faces of those nodes
  // that are vertices of another foil): on its own concave edges (its
  // seeds: it must pass there, a finer mesh does not help) or free (a finer
  // mesh gives room to move away)
  struct Contacts {
    int NumFoils = 0;
    int NumNodes = 0;
    int NumVertSeeds = 0;
    int NumVertFree = 0;
    // (apart) the foils / nodes on the concave faces of other sets: not a
    // contact, a local move cannot remove it
    int NumConcFoils = 0;
    int NumConcNodes = 0;
    // surface edges (not concave) shared by two or more foils
    int NumSharedSurfE = 0;
    // edges where two foils touch without crossing (EdgeTouch)
    int NumTouchE = 0;
  };
  struct Result {
    int Passes = 0;
    // foils traced again and replaced / kept (could not be traced)
    int NumReplaced = 0;
    int NumKept = 0;
    // foils still using forbidden nodes at the end
    int NumStillBad = 0;
    // the contacts before and after (always with both rules, whatever is
    // selected)
    Contacts Before, After;
  };

  // TRACE of the foil of a task (1 based id) with the other foils fixed:
  // the nodes Off switched off, the variables only in Region (per node),
  // the nodes Keep hard (the concave nodes the old foil took). Sol: the
  // nodes of its new foil. True if traced
  typedef std::function<bool(int, const std::set<int> &,
                             const std::vector<bool> &,
                             const std::vector<int> &, std::vector<bool> &)>
      TraceFn;

  // the BAND around the foil Id: the faces of the foil and Rings rings of
  // faces around (sharing a vertex), all their nodes. VertFaces: the faces
  // of each vertex
  static void BandAround(const int Id, const std::vector<int> &FoilOfNode,
                         const std::vector<std::vector<int>> &TetraInternalFaces,
                         const std::map<int, std::vector<int>> &VertFaces,
                         const int Rings, std::vector<bool> &Region) {
    Region.assign(FoilOfNode.size(), false);
    std::set<int> Faces;
    for (size_t n = 0; n < FoilOfNode.size(); n++)
      if (FoilOfNode[n] == Id)
        Faces.insert(Field::FrameFieldM3Graph::ElemOfNode((int)n));
    std::set<int> Front = Faces;
    for (int r = 0; r < Rings; r++) {
      std::set<int> Next;
      for (int f : Front)
        for (int v : TetraInternalFaces[f]) {
          auto It = VertFaces.find(v);
          if (It == VertFaces.end())
            continue;
          for (int g : It->second)
            if (Faces.insert(g).second)
              Next.insert(g);
        }
      Front.swap(Next);
    }
    for (int f : Faces)
      for (int d = 0; d < 3; d++) {
        int n = Field::FrameFieldM3Graph::NodeOfElemDir(f, d);
        if ((n >= 0) && (n < (int)Region.size()))
          Region[n] = true;
      }
  }

  // FORCE MANIFOLD: the M3 nodes to switch off so that a foil cannot touch
  // the traced ones with a sheet TANGENT to them. Traced: the nodes of the
  // foils traced (non zero). At the vertices of the foils, each face around
  // (not of the foils) loses the node of the direction of the foil, carried
  // from the foil face by the frame transport (FollowDirection): a sheet
  // there would touch the foil at the vertex / edge on its side or go on
  // beyond its border (non manifold). The nodes across the foil (T
  // junctions) stay. At all the vertices of the foils, internal and on the
  // surface (SkipV: vertices not counted, none by default). Off: the nodes
  // (added). Returns their number.
  template <class AccumType>
  static int TangentNodesAtFoils(
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::vector<FrameType> &FacesFrameField,
      const std::vector<AccumType> &Traced, std::set<int> &Off,
      const std::set<int> *SkipV = nullptr) {
    // vertex -> the traced nodes (face, direction) around it
    std::map<int, std::vector<std::pair<int, int>>> VertFoilNodes;
    std::set<int> FoilF;
    for (size_t n = 0; n < Traced.size(); n++) {
      if (!Traced[n])
        continue;
      int f = Field::FrameFieldM3Graph::ElemOfNode((int)n);
      int d = -1;
      for (int k = 0; k < 3; k++)
        if (Field::FrameFieldM3Graph::NodeOfElemDir(f, k) == (int)n)
          d = k;
      if (d < 0)
        continue;
      FoilF.insert(f);
      for (int v : TetraInternalFaces[f])
        if ((SkipV == nullptr) || (SkipV->count(v) == 0))
          VertFoilNodes[v].push_back(std::make_pair(f, d));
    }
    size_t Before = Off.size();
    for (size_t g = 0; g < TetraInternalFaces.size(); g++) {
      if (FoilF.count((int)g) > 0)
        continue;
      for (int v : TetraInternalFaces[g]) {
        auto It = VertFoilNodes.find(v);
        if (It == VertFoilNodes.end())
          continue;
        for (auto &FD : It->second) {
          int dg = FacesFrameField[g].FollowDirection(
                       FacesFrameField[FD.first], FD.second) %
                   3;
          Off.insert(Field::FrameFieldM3Graph::NodeOfElemDir((int)g, dg));
        }
      }
    }
    return (int)(Off.size() - Before);
  }

  // (EDGE TANGENCY for the sequence: in MeshVolumeDecomposer::
  // ApplySequenceMods, by the arcs of the graph)

  // CONCAVE FACES OF THE OTHER SETS: the faces of the concave nodes (the
  // seeds, G.NodesOnConcaveE) are reserved to their own set: a foil of
  // another set using them would take the seeds of that set. All the nodes
  // of the faces of the concave nodes not allowed are switched off.
  // Allowed: the chain (label) is one of Chains and, if PieceEdges is not
  // empty, the concave edge of the face (an edge of the face in ConcaveE)
  // is one of PieceEdges. Off: the nodes (added). Returns the number of
  // faces.
  static int OtherConcaveFacesNodes(
      const Geo::LabelNeighOrientedGraph<ScalarType> &G,
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::set<int> &Chains, const std::set<EdgeType> &PieceEdges,
      const std::set<EdgeType> &ConcaveE, std::set<int> &Off) {
    // the concave edge of a face ((-1,-1) none)
    auto EdgeOf = [&](int f) {
      const std::vector<int> &F = TetraInternalFaces[f];
      for (size_t j = 0; j < F.size(); j++) {
        int a = F[j], b = F[(j + 1) % F.size()];
        EdgeType K(std::min(a, b), std::max(a, b));
        if (ConcaveE.count(K) > 0)
          return K;
      }
      return EdgeType(-1, -1);
    };
    auto Allowed = [&](size_t i, int f) {
      bool A = (Chains.count(G.NodesOnConcaveELabel[i]) > 0);
      if (A && !PieceEdges.empty())
        A = (PieceEdges.count(EdgeOf(f)) > 0);
      return A;
    };
    std::set<int> Faces;
    for (size_t i = 0; i < G.NodesOnConcaveE.size(); i++) {
      if (i >= G.NodesOnConcaveELabel.size())
        continue;
      int f = Field::FrameFieldM3Graph::ElemOfNode(G.NodesOnConcaveE[i]);
      if (!Allowed(i, f))
        Faces.insert(f);
    }
    // a face of an allowed node stays usable even if another (not allowed)
    // node is on it
    for (size_t i = 0; i < G.NodesOnConcaveE.size(); i++) {
      if (i >= G.NodesOnConcaveELabel.size())
        continue;
      int f = Field::FrameFieldM3Graph::ElemOfNode(G.NodesOnConcaveE[i]);
      if ((Faces.count(f) > 0) && Allowed(i, f))
        Faces.erase(f);
    }
    for (int f : Faces)
      for (int d = 0; d < 3; d++)
        Off.insert(Field::FrameFieldM3Graph::NodeOfElemDir(f, d));
    return (int)Faces.size();
  }

  // ALL THE FACES THROUGH A CONCAVE EDGE OF THE OTHER SETS (not only the
  // faces of their concave nodes, OtherConcaveFacesNodes): a foil of a set
  // never touches a concave edge of another set. The chain of each concave
  // edge from the concave nodes on it; an edge without concave nodes takes
  // the chain going on through a vertex with two concave edges only (left
  // free if none). A face with a concave edge of Chains stays usable. Off:
  // the nodes (added). Returns the number of faces
  static int OtherConcaveEdgeFacesNodes(
      const Geo::LabelNeighOrientedGraph<ScalarType> &G,
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::set<int> &Chains, const std::set<EdgeType> &ConcaveE,
      std::set<int> &Off) {
    auto Key = [](int a, int b) {
      return EdgeType(std::min(a, b), std::max(a, b));
    };
    // the chains of each concave edge from its concave nodes
    std::map<EdgeType, std::set<int>> EdgeChains;
    for (size_t i = 0; i < G.NodesOnConcaveE.size(); i++) {
      if (i >= G.NodesOnConcaveELabel.size())
        continue;
      const std::vector<int> &F =
          TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode(
              G.NodesOnConcaveE[i])];
      for (size_t j = 0; j < F.size(); j++) {
        EdgeType K = Key(F[j], F[(j + 1) % F.size()]);
        if (ConcaveE.count(K) > 0)
          EdgeChains[K].insert(G.NodesOnConcaveELabel[i]);
      }
    }
    // the edges without nodes: the chain going on through a vertex with
    // two concave edges (until nothing changes)
    std::map<int, std::vector<EdgeType>> VertE;
    for (const EdgeType &E : ConcaveE) {
      VertE[E.first].push_back(E);
      VertE[E.second].push_back(E);
    }
    for (bool Changed = true; Changed;) {
      Changed = false;
      for (const EdgeType &E : ConcaveE) {
        if (EdgeChains.count(E) > 0)
          continue;
        for (int v : {E.first, E.second}) {
          const std::vector<EdgeType> &VE = VertE[v];
          if (VE.size() != 2)
            continue;
          const EdgeType &O = (VE[0] == E) ? VE[1] : VE[0];
          auto It = EdgeChains.find(O);
          if (It == EdgeChains.end())
            continue;
          EdgeChains[E] = It->second;
          Changed = true;
          break;
        }
      }
    }
    // own (a chain of Chains), other (only other chains), free (unknown)
    auto Own = [&](const EdgeType &K) {
      auto It = EdgeChains.find(K);
      if (It == EdgeChains.end())
        return false;
      for (int c : It->second)
        if (Chains.count(c) > 0)
          return true;
      return false;
    };
    auto Other = [&](const EdgeType &K) {
      return (EdgeChains.count(K) > 0) && !Own(K);
    };
    int NumFaces = 0;
    for (size_t f = 0; f < TetraInternalFaces.size(); f++) {
      const std::vector<int> &F = TetraInternalFaces[f];
      bool HasOther = false, HasOwn = false;
      for (size_t j = 0; j < F.size(); j++) {
        EdgeType K = Key(F[j], F[(j + 1) % F.size()]);
        if (ConcaveE.count(K) == 0)
          continue;
        HasOther = HasOther || Other(K);
        HasOwn = HasOwn || Own(K);
      }
      if (!HasOther || HasOwn)
        continue;
      NumFaces++;
      for (int d = 0; d < 3; d++)
        Off.insert(Field::FrameFieldM3Graph::NodeOfElemDir((int)f, d));
    }
    return NumFaces;
  }

  // the nodes forbidden to the foil of task Id (1 based): FoilOfNode, the
  // task of each node (0: none); TaskChains, the chains of each task
  // THE EDGES WHERE FOIL Id TOUCHES ANOTHER FOIL without crossing (see
  // Param::EdgeTouch): both ending on the edge (an L), or both through it
  // with the faces of the other on the same side; not the concave edges
  static std::set<EdgeType>
  TouchEdges(const int Id, const std::vector<int> &FoilOfNode,
             const std::vector<std::vector<int>> &TetraInternalFaces,
             const std::set<EdgeType> &ConcaveE,
             const std::vector<CoordType> &VertPos,
             // (to tell apart two sheets of the SAME foil at an edge: their
             // directions; nullptr: not done)
             const std::vector<FrameType> *FacesFrameField = nullptr) {
    const std::vector<CoordType> &VP = VertPos;
    // per edge, the faces of foil Id there (face, direction, third vertex)
    std::map<EdgeType, std::vector<std::array<int, 3>>> OwnF;
    // per edge, per foil, the third vertices of its faces there
    std::map<EdgeType, std::map<int, std::vector<int>>> EF;
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      int t = FoilOfNode[n];
      if (t <= 0)
        continue;
      const std::vector<int> &F =
          TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode((int)n)];
      if (F.size() != 3)
        continue;
      for (int j = 0; j < 3; j++) {
        int a = F[j], b = F[(j + 1) % 3], c = F[(j + 2) % 3];
        EF[EdgeType(std::min(a, b), std::max(a, b))][t].push_back(c);
        if (t == Id) {
          int f = Field::FrameFieldM3Graph::ElemOfNode((int)n);
          int d = -1;
          for (int k = 0; k < 3; k++)
            if (Field::FrameFieldM3Graph::NodeOfElemDir(f, k) == (int)n)
              d = k;
          OwnF[EdgeType(std::min(a, b), std::max(a, b))].push_back({f, d, c});
        }
      }
    }
    // the angle of a vertex around the edge (in the plane normal to it)
    auto AngleAround = [&](const EdgeType &E, int v) {
      CoordType D = VP[E.second] - VP[E.first];
      D.Normalize();
      CoordType Ref = (std::fabs(D.X) < 0.9) ? CoordType(1, 0, 0)
                                             : CoordType(0, 1, 0);
      CoordType U = Ref - D * Geo::Dot(Ref, D);
      U.Normalize();
      CoordType W = Geo::Cross(D, U);
      CoordType R = VP[v] - VP[E.first];
      return std::atan2(Geo::Dot(R, W), Geo::Dot(R, U));
    };
    // b in the arc from a0 to a1 (counter clockwise)
    auto InArc = [](double a0, double a1, double b) {
      const double TwoPi = 2 * M_PI;
      auto Norm = [&](double x) {
        while (x < 0)
          x += TwoPi;
        while (x >= TwoPi)
          x -= TwoPi;
        return x;
      };
      return Norm(b - a0) < Norm(a1 - a0);
    };
    std::set<EdgeType> TouchE;
    for (auto &EE : EF) {
      if (ConcaveE.count(EE.first) > 0)
        continue;
      auto ItId = EE.second.find(Id);
      // if ((ItId == EE.second.end()) || (ItId->second.size() != 2))
      //   continue;
      if (ItId == EE.second.end())
        continue;
      // L CONTACT: the foil and another one both ENDING on the edge (one
      // face each): they touch along it (e.g. orthogonal) without
      // crossing. (One face and two faces: a T junction, allowed)
      if (ItId->second.size() == 1) {
        for (auto &TO : EE.second)
          if ((TO.first != Id) && (TO.second.size() == 1))
            TouchE.insert(EE.first);
        continue;
      }
      // TWO SHEETS OF THE SAME FOIL at the edge (four faces, two by two
      // with the same direction, the two directions different): the same
      // test between the two sheets (a set traced as one foil can give two
      // sheets that touch)
      if ((ItId->second.size() == 4) && (FacesFrameField != nullptr)) {
        const std::vector<std::array<int, 3>> &OF = OwnF[EE.first];
        auto SameDir = [&](const std::array<int, 3> &A,
                           const std::array<int, 3> &B) {
          if (A[0] == B[0])
            return A[1] == B[1];
          return ((*FacesFrameField)[A[0]].FollowDirection(
                      (*FacesFrameField)[B[0]], B[1]) %
                  3) == A[1];
        };
        if (OF.size() == 4) {
          // the face paired with the first one (same direction)
          int Mate = -1;
          for (int k = 1; k < 4; k++)
            if (SameDir(OF[0], OF[k]))
              Mate = k;
          if (Mate > 0) {
            std::vector<int> Others;
            for (int k = 1; k < 4; k++)
              if (k != Mate)
                Others.push_back(k);
            if (SameDir(OF[Others[0]], OF[Others[1]]) &&
                !SameDir(OF[0], OF[Others[0]])) {
              double A0 = AngleAround(EE.first, OF[0][2]);
              double A1 = AngleAround(EE.first, OF[Mate][2]);
              bool In0 = InArc(A0, A1, AngleAround(EE.first, OF[Others[0]][2]));
              bool In1 = InArc(A0, A1, AngleAround(EE.first, OF[Others[1]][2]));
              if (In0 == In1)
                TouchE.insert(EE.first);
            }
          }
        }
        continue;
      }
      if (ItId->second.size() != 2)
        continue;
      double A0 = AngleAround(EE.first, ItId->second[0]);
      double A1 = AngleAround(EE.first, ItId->second[1]);
      for (auto &TO : EE.second) {
        if ((TO.first == Id) || (TO.second.size() != 2))
          continue;
        bool In0 = InArc(A0, A1, AngleAround(EE.first, TO.second[0]));
        bool In1 = InArc(A0, A1, AngleAround(EE.first, TO.second[1]));
        // (the same side: touching, not crossing)
        if (In0 == In1)
          TouchE.insert(EE.first);
      }
    }
    return TouchE;
  }

  static void ForbiddenNodes(
      const int Id, const std::vector<int> &FoilOfNode,
      const std::vector<std::vector<int>> &TaskChains,
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::vector<FrameType> &FacesFrameField,
      const Geo::LabelNeighOrientedGraph<ScalarType> &G,
      const std::set<EdgeType> &ConcaveE, const Param &P,
      std::set<int> &Off, const std::set<int> *SkipV = nullptr,
      const std::set<EdgeType> *SurfE = nullptr) {
    // SURFACE EDGE ONCE: the surface edges (not concave) of the other foils
    // forbidden to this one, in every direction
    if (P.SurfaceEdgeOnce && (SurfE != nullptr)) {
      std::set<EdgeType> OtherE;
      for (size_t n = 0; n < FoilOfNode.size(); n++) {
        if ((FoilOfNode[n] <= 0) || (FoilOfNode[n] == Id))
          continue;
        const std::vector<int> &F =
            TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode((int)n)];
        for (size_t j = 0; j < F.size(); j++) {
          int a = F[j], b = F[(j + 1) % F.size()];
          EdgeType E(std::min(a, b), std::max(a, b));
          if ((SurfE->count(E) > 0) && (ConcaveE.count(E) == 0))
            OtherE.insert(E);
        }
      }
      if (!OtherE.empty())
        for (size_t f = 0; f < TetraInternalFaces.size(); f++) {
          const std::vector<int> &F = TetraInternalFaces[f];
          bool On = false;
          for (size_t j = 0; (j < F.size()) && !On; j++) {
            int a = F[j], b = F[(j + 1) % F.size()];
            On = (OtherE.count(EdgeType(std::min(a, b), std::max(a, b))) > 0);
          }
          if (!On)
            continue;
          // (not the faces of the other foils: off anyway)
          bool OfOther = false;
          for (int d = 0; d < 3; d++) {
            int n = Field::FrameFieldM3Graph::NodeOfElemDir((int)f, d);
            if ((n < (int)FoilOfNode.size()) && (FoilOfNode[n] > 0) &&
                (FoilOfNode[n] != Id))
              OfOther = true;
          }
          if (OfOther)
            continue;
          for (int d = 0; d < 3; d++)
            Off.insert(Field::FrameFieldM3Graph::NodeOfElemDir((int)f, d));
        }
    }
    if (P.ForceManifold && P.VertexTangent) {
      // the other foils only
      std::vector<int> Others = FoilOfNode;
      for (auto &t : Others)
        if (t == Id)
          t = 0;
      TangentNodesAtFoils(TetraInternalFaces, FacesFrameField, Others, Off,
                          SkipV);
    }
    // ARC TANGENCY: the nodes linked to the other foils by their arcs (not
    // on the faces of the other foils)
    if (P.ForceManifold && P.ArcTangent) {
      std::set<int> OtherF;
      for (size_t n = 0; n < FoilOfNode.size(); n++)
        if ((FoilOfNode[n] > 0) && (FoilOfNode[n] != Id))
          OtherF.insert(Field::FrameFieldM3Graph::ElemOfNode((int)n));
      for (size_t n = 0; n < FoilOfNode.size(); n++) {
        if ((FoilOfNode[n] <= 0) || (FoilOfNode[n] == Id) ||
            (n >= G.N.size()))
          continue;
        for (size_t l = 0; l < G.N[n].size(); l++)
          for (size_t k = 0; k < G.N[n][l].size(); k++) {
            // (not the M3 switch arcs: different directions, not tangent)
            if (G.N[n][l][k].Deviation)
              continue;
            int m = G.N[n][l][k].N;
            if ((m < 0) ||
                (OtherF.count(Field::FrameFieldM3Graph::ElemOfNode(m)) > 0))
              continue;
            Off.insert(m);
          }
      }
    }
    // POINT CONTACTS: the vertices of the foil shared with another foil
    // without a shared edge through them; not the vertices of the concave
    // edges (the foils meet there by construction)
    if (P.ForceManifold && P.PointContacts) {
      int NumTasks = 0;
      for (int t : FoilOfNode)
        NumTasks = std::max(NumTasks, t);
      std::vector<std::set<int>> FoilV(NumTasks + 1);
      std::vector<std::set<EdgeType>> FoilE(NumTasks + 1);
      std::set<int> OtherF;
      for (size_t n = 0; n < FoilOfNode.size(); n++) {
        int t = FoilOfNode[n];
        if (t <= 0)
          continue;
        int f = Field::FrameFieldM3Graph::ElemOfNode((int)n);
        if (t != Id)
          OtherF.insert(f);
        const std::vector<int> &F = TetraInternalFaces[f];
        for (size_t j = 0; j < F.size(); j++) {
          int a = F[j], b = F[(j + 1) % F.size()];
          FoilV[t].insert(a);
          FoilE[t].insert(EdgeType(std::min(a, b), std::max(a, b)));
        }
      }
      std::set<int> ConcV;
      for (auto &E : ConcaveE) {
        ConcV.insert(E.first);
        ConcV.insert(E.second);
      }
      std::set<int> PointV;
      if ((Id >= 1) && (Id <= NumTasks))
        for (int v : FoilV[Id]) {
          if (ConcV.count(v) > 0)
            continue;
          for (int t = 1; t <= NumTasks; t++) {
            if ((t == Id) || (FoilV[t].count(v) == 0))
              continue;
            bool SharedE = false;
            for (auto &E : FoilE[Id])
              if (((E.first == v) || (E.second == v)) &&
                  (FoilE[t].count(E) > 0)) {
                SharedE = true;
                break;
              }
            if (!SharedE) {
              PointV.insert(v);
              break;
            }
          }
        }
      // the star of those vertices (not the faces of the other foils)
      if (!PointV.empty())
        for (size_t g = 0; g < TetraInternalFaces.size(); g++) {
          if (OtherF.count((int)g) > 0)
            continue;
          bool In = false;
          for (int v : TetraInternalFaces[g])
            if (PointV.count(v) > 0)
              In = true;
          if (!In)
            continue;
          for (int d = 0; d < 3; d++)
            Off.insert(Field::FrameFieldM3Graph::NodeOfElemDir((int)g, d));
        }
    }
    // EDGE TOUCH: the edges of the foil shared with another foil that
    // touches it there without crossing (the two faces of the other on the
    // same side of the two faces of this one, around the edge); not the
    // concave edges
    if (P.ForceManifold && P.EdgeTouch && (P.VertPos != nullptr)) {
      // (TouchEdges)
      std::set<EdgeType> TouchE =
          TouchEdges(Id, FoilOfNode, TetraInternalFaces, ConcaveE, *P.VertPos,
                     &FacesFrameField);
      if (!TouchE.empty()) {
        std::set<int> OtherF;
        for (size_t n = 0; n < FoilOfNode.size(); n++)
          if ((FoilOfNode[n] > 0) && (FoilOfNode[n] != Id))
            OtherF.insert(Field::FrameFieldM3Graph::ElemOfNode((int)n));
        for (size_t g = 0; g < TetraInternalFaces.size(); g++) {
          const std::vector<int> &F = TetraInternalFaces[g];
          bool On = false;
          for (size_t j = 0; (j < F.size()) && !On; j++) {
            int a = F[j], b = F[(j + 1) % F.size()];
            On = (TouchE.count(EdgeType(std::min(a, b), std::max(a, b))) > 0);
          }
          if (!On || (OtherF.count((int)g) > 0))
            continue;
          for (int d = 0; d < 3; d++)
            Off.insert(Field::FrameFieldM3Graph::NodeOfElemDir((int)g, d));
        }
      }
    }
    // ITS OWN concave nodes (its seeds) always active: only the nodes of
    // the others' contacts are off, never the ones it has to cover
    if ((Id >= 1) && (Id <= (int)TaskChains.size())) {
      std::set<int> Own(TaskChains[Id - 1].begin(), TaskChains[Id - 1].end());
      for (size_t i = 0; i < G.NodesOnConcaveE.size(); i++)
        if ((i < G.NodesOnConcaveELabel.size()) &&
            (Own.count(G.NodesOnConcaveELabel[i]) > 0))
          Off.erase(G.NodesOnConcaveE[i]);
    }
    if (P.ReserveConcave && (Id >= 1) && (Id <= (int)TaskChains.size())) {
      std::set<int> Chains(TaskChains[Id - 1].begin(),
                           TaskChains[Id - 1].end());
      // by chain: all the concave edges of the chains of the set are
      // usable (no piece filter)
      OtherConcaveFacesNodes(G, TetraInternalFaces, Chains, std::set<EdgeType>(),
                             ConcaveE, Off);
    }
  }

  static Contacts CountContacts(
      const std::vector<int> &FoilOfNode,
      const std::vector<std::vector<int>> &TaskChains,
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::vector<FrameType> &FacesFrameField,
      const Geo::LabelNeighOrientedGraph<ScalarType> &G,
      const std::set<EdgeType> &ConcaveE, const Param &P,
      const std::set<EdgeType> *SurfE = nullptr) {
    Contacts C;
    if (SurfE != nullptr) {
      std::set<EdgeType> Shared;
      SharedSurfaceEdges(FoilOfNode, TetraInternalFaces, *SurfE, ConcaveE,
                         Shared);
      C.NumSharedSurfE = (int)Shared.size();
    }
    const int NumTasks = (int)TaskChains.size();
    // the vertices of each foil
    std::vector<std::set<int>> FoilV(NumTasks + 1);
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      int t = FoilOfNode[n];
      if ((t < 1) || (t > NumTasks))
        continue;
      for (int v : TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode(
               (int)n)])
        FoilV[t].insert(v);
    }
    // the contacts only (tangent, point contacts); the concave faces of the
    // other sets apart
    Param PC = P;
    PC.ReserveConcave = false;
    Param PR = P;
    PR.ForceManifold = false;
    PR.ReserveConcave = true;
    for (int Id = 1; Id <= NumTasks; Id++) {
      {
        std::set<int> OffR;
        ForbiddenNodes(Id, FoilOfNode, TaskChains, TetraInternalFaces,
                       FacesFrameField, G, ConcaveE, PR, OffR);
        int NR = 0;
        for (int n : OffR)
          if ((n >= 0) && (n < (int)FoilOfNode.size()) &&
              (FoilOfNode[n] == Id))
            NR++;
        if (NR > 0) {
          C.NumConcFoils++;
          C.NumConcNodes += NR;
        }
      }
      std::set<int> Off;
      ForbiddenNodes(Id, FoilOfNode, TaskChains, TetraInternalFaces,
                     FacesFrameField, G, ConcaveE, PC, Off);
      // its seed vertices: the vertices of the concave edges of its own
      // concave nodes
      std::set<int> SeedV;
      {
        std::set<int> Own(TaskChains[Id - 1].begin(),
                          TaskChains[Id - 1].end());
        for (size_t i = 0; i < G.NodesOnConcaveE.size(); i++) {
          if ((i >= G.NodesOnConcaveELabel.size()) ||
              (Own.count(G.NodesOnConcaveELabel[i]) == 0))
            continue;
          const std::vector<int> &F = TetraInternalFaces
              [Field::FrameFieldM3Graph::ElemOfNode(G.NodesOnConcaveE[i])];
          for (size_t j = 0; j < F.size(); j++) {
            int a = F[j], b = F[(j + 1) % F.size()];
            if (ConcaveE.count(EdgeType(std::min(a, b), std::max(a, b))) > 0) {
              SeedV.insert(a);
              SeedV.insert(b);
            }
          }
        }
      }
      int NB = 0;
      std::set<int> ContactV;
      for (int n : Off) {
        if ((n < 0) || (n >= (int)FoilOfNode.size()) || (FoilOfNode[n] != Id))
          continue;
        NB++;
        for (int v :
             TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode(n)])
          for (int t = 1; t <= NumTasks; t++)
            if ((t != Id) && (FoilV[t].count(v) > 0)) {
              ContactV.insert(v);
              break;
            }
      }
      if (NB == 0)
        continue;
      C.NumFoils++;
      C.NumNodes += NB;
      for (int v : ContactV)
        if (SeedV.count(v) > 0)
          C.NumVertSeeds++;
        else
          C.NumVertFree++;
    }
    // the edges where two foils touch without crossing (all the foils)
    if (P.VertPos != nullptr) {
      std::set<EdgeType> AllT;
      for (int Id = 1; Id <= NumTasks; Id++) {
        std::set<EdgeType> T1 = TouchEdges(Id, FoilOfNode, TetraInternalFaces,
                                           ConcaveE, *P.VertPos,
                                           &FacesFrameField);
        AllT.insert(T1.begin(), T1.end());
      }
      C.NumTouchE = (int)AllT.size();
    }
    return C;
  }

  static void PrintContacts(const char *When, const Contacts &C) {
    std::cout << "*** Untangle, contacts " << When << ": " << C.NumFoils
              << " foils with forbidden nodes, " << C.NumNodes
              << " nodes; contact vertices " << C.NumVertSeeds
              << " on their own concave edges (seeds), " << C.NumVertFree
              << " free" << std::endl;
  }

  // the vertices of each foil (index: task id, 1 based)
  static void FoilVertices(const std::vector<int> &FoilOfNode,
                           const int NumTasks,
                           const std::vector<std::vector<int>> &TetraInternalFaces,
                           std::vector<std::set<int>> &FoilV) {
    FoilV.assign(NumTasks + 1, std::set<int>());
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      int t = FoilOfNode[n];
      if ((t < 1) || (t > NumTasks))
        continue;
      for (int v : TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode(
               (int)n)])
        FoilV[t].insert(v);
    }
  }

  // the CONTACT VERTICES of the foil Id: the vertices of the faces of its
  // forbidden nodes (Off) that are vertices of another foil
  static void ContactVertsOf(const int Id, const std::set<int> &Off,
                             const std::vector<int> &FoilOfNode,
                             const std::vector<std::set<int>> &FoilV,
                             const std::vector<std::vector<int>> &TetraInternalFaces,
                             std::set<int> &ContactV) {
    ContactV.clear();
    for (int n : Off) {
      if ((n < 0) || (n >= (int)FoilOfNode.size()) || (FoilOfNode[n] != Id))
        continue;
      for (int v : TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode(n)])
        for (size_t t = 1; t < FoilV.size(); t++)
          if (((int)t != Id) && (FoilV[t].count(v) > 0)) {
            ContactV.insert(v);
            break;
          }
    }
  }

  // the surface edges of the tet mesh (edges of the faces of one tetra)
  static void SurfaceEdges(const std::vector<std::vector<int>> &Tetra,
                           std::set<EdgeType> &SurfE) {
    SurfE.clear();
    std::map<std::array<int, 3>, int> FaceCount;
    for (auto &T : Tetra)
      for (int f = 0; f < 4; f++) {
        std::array<int, 3> K;
        int j = 0;
        for (int i = 0; i < 4; i++)
          if (i != f)
            K[j++] = T[i];
        std::sort(K.begin(), K.end());
        FaceCount[K]++;
      }
    for (auto &FC : FaceCount)
      if (FC.second == 1)
        for (int i = 0; i < 3; i++) {
          int a = FC.first[i], b = FC.first[(i + 1) % 3];
          SurfE.insert(EdgeType(std::min(a, b), std::max(a, b)));
        }
  }

  // the SHARED SURFACE EDGES: surface edges (not concave) on faces of two
  // or more foils (a surface edge is the border of one foil only)
  static void SharedSurfaceEdges(
      const std::vector<int> &FoilOfNode,
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::set<EdgeType> &SurfE, const std::set<EdgeType> &ConcaveE,
      std::set<EdgeType> &Shared) {
    Shared.clear();
    std::map<EdgeType, std::set<int>> FoilsOfE;
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      if (FoilOfNode[n] <= 0)
        continue;
      const std::vector<int> &F =
          TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode((int)n)];
      for (size_t j = 0; j < F.size(); j++) {
        int a = F[j], b = F[(j + 1) % F.size()];
        EdgeType E(std::min(a, b), std::max(a, b));
        if ((SurfE.count(E) > 0) && (ConcaveE.count(E) == 0))
          FoilsOfE[E].insert(FoilOfNode[n]);
      }
    }
    for (auto &FE : FoilsOfE)
      if (FE.second.size() >= 2)
        Shared.insert(FE.first);
  }

  // THE CONFLICTS (debug, the foils traced without the constraints of the
  // sequence): the nodes of each foil forbidden by the others, all the
  // rules (as CountContacts). Conflict[n]: node n of a foil in conflict.
  // Returns their number
  static int ConflictNodes(
      const std::vector<int> &FoilOfNode,
      const std::vector<std::vector<int>> &TaskChains,
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::vector<FrameType> &FacesFrameField,
      const Geo::LabelNeighOrientedGraph<ScalarType> &G,
      const std::set<EdgeType> &ConcaveE, const Param &P,
      std::vector<char> &Conflict, const std::set<EdgeType> *SurfE = nullptr) {
    Param CP = P;
    CP.ForceManifold = true;
    CP.ReserveConcave = true;
    CP.ArcTangent = true;
    CP.VertexTangent = true;
    CP.PointContacts = true;
    Conflict.assign(FoilOfNode.size(), 0);
    int Num = 0;
    for (int Id = 1; Id <= (int)TaskChains.size(); Id++) {
      std::set<int> Off;
      ForbiddenNodes(Id, FoilOfNode, TaskChains, TetraInternalFaces,
                     FacesFrameField, G, ConcaveE, CP, Off, nullptr, SurfE);
      for (int n : Off)
        if ((n >= 0) && (n < (int)FoilOfNode.size()) &&
            (FoilOfNode[n] == Id) && !Conflict[n]) {
          Conflict[n] = 1;
          Num++;
        }
    }
    return Num;
  }

  // all the contact vertices of all the foils (where to refine); SurfE
  // (optional): the surface edges, the ends of the shared ones too
  static void AllContactVertices(
      const std::vector<int> &FoilOfNode,
      const std::vector<std::vector<int>> &TaskChains,
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::vector<FrameType> &FacesFrameField,
      const Geo::LabelNeighOrientedGraph<ScalarType> &G,
      const std::set<EdgeType> &ConcaveE, const Param &P,
      std::set<int> &AllV, const std::set<EdgeType> *SurfE = nullptr) {
    AllV.clear();
    if (SurfE != nullptr) {
      std::set<EdgeType> Shared;
      SharedSurfaceEdges(FoilOfNode, TetraInternalFaces, *SurfE, ConcaveE,
                         Shared);
      for (auto &E : Shared) {
        AllV.insert(E.first);
        AllV.insert(E.second);
      }
    }
    const int NumTasks = (int)TaskChains.size();
    std::vector<std::set<int>> FoilV;
    FoilVertices(FoilOfNode, NumTasks, TetraInternalFaces, FoilV);
    for (int Id = 1; Id <= NumTasks; Id++) {
      std::set<int> Off, CV;
      ForbiddenNodes(Id, FoilOfNode, TaskChains, TetraInternalFaces,
                     FacesFrameField, G, ConcaveE, P, Off);
      ContactVertsOf(Id, Off, FoilOfNode, FoilV, TetraInternalFaces, CV);
      AllV.insert(CV.begin(), CV.end());
    }
  }

  // the faces within Rings rings (by the vertices) of the vertices V: ring
  // 1 the star of the vertices
  static void FacesAroundVerts(const std::set<int> &V,
                               const std::vector<std::vector<int>> &TetraInternalFaces,
                               const std::map<int, std::vector<int>> &VertFaces,
                               const int Rings, std::set<int> &Faces) {
    Faces.clear();
    std::set<int> FrontV = V, DoneV;
    for (int r = 0; r < std::max(1, Rings); r++) {
      std::set<int> NextV;
      for (int v : FrontV) {
        if (!DoneV.insert(v).second)
          continue;
        auto It = VertFaces.find(v);
        if (It == VertFaces.end())
          continue;
        for (int f : It->second)
          if (Faces.insert(f).second)
            for (int w : TetraInternalFaces[f])
              if (DoneV.count(w) == 0)
                NextV.insert(w);
      }
      FrontV.swap(NextV);
    }
  }

  // ------------------------------------------------------------------------
  // TRANSFER BY POSITION (the mesh refined: the foils and the concave chains
  // found again on the new faces). The refinements split edges, the new
  // vertices are on the old edges: a new face lies on an old face if its
  // three vertices are on that triangle
  // ------------------------------------------------------------------------

  // triangles with a label and a direction (the old foil faces, the old
  // concave faces)
  struct Captured {
    std::vector<std::array<CoordType, 3>> Tri;
    std::vector<int> Label;
    std::vector<CoordType> Dir;
    // (concave) the concave edge of the face
    std::vector<std::array<CoordType, 2>> Seg;
  };

  // the foils: each foil face with its task and the direction of its node
  static void CaptureFoils(const std::vector<int> &FoilOfNode,
                           const std::vector<std::vector<int>> &TetraInternalFaces,
                           const std::vector<CoordType> &VertPos,
                           const std::vector<FrameType> &FacesFrameField,
                           Captured &C) {
    C = Captured();
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      if (FoilOfNode[n] <= 0)
        continue;
      int f = Field::FrameFieldM3Graph::ElemOfNode((int)n);
      int d = -1;
      for (int k = 0; k < 3; k++)
        if (Field::FrameFieldM3Graph::NodeOfElemDir(f, k) == (int)n)
          d = k;
      if (d < 0)
        continue;
      const std::vector<int> &F = TetraInternalFaces[f];
      C.Tri.push_back({VertPos[F[0]], VertPos[F[1]], VertPos[F[2]]});
      C.Label.push_back(FoilOfNode[n]);
      CoordType D = FacesFrameField[f].GetDirection(d);
      D.Normalize();
      C.Dir.push_back(D);
    }
  }

  // the concave nodes: the face, its chain, its normal and its concave edge
  static void CaptureConcave(const Geo::LabelNeighOrientedGraph<ScalarType> &G,
                             const std::vector<std::vector<int>> &TetraInternalFaces,
                             const std::vector<CoordType> &VertPos,
                             const std::set<EdgeType> &ConcaveE, Captured &C) {
    C = Captured();
    for (size_t i = 0; i < G.NodesOnConcaveE.size(); i++) {
      if (i >= G.NodesOnConcaveELabel.size())
        continue;
      int f = Field::FrameFieldM3Graph::ElemOfNode(G.NodesOnConcaveE[i]);
      const std::vector<int> &F = TetraInternalFaces[f];
      int a = -1, b = -1;
      for (size_t j = 0; j < F.size(); j++) {
        int x = F[j], y = F[(j + 1) % F.size()];
        if (ConcaveE.count(EdgeType(std::min(x, y), std::max(x, y))) > 0) {
          a = x;
          b = y;
        }
      }
      if (a < 0)
        continue;
      C.Tri.push_back({VertPos[F[0]], VertPos[F[1]], VertPos[F[2]]});
      C.Label.push_back(G.NodesOnConcaveELabel[i]);
      CoordType N = Geo::Cross(VertPos[F[1]] - VertPos[F[0]],
                               VertPos[F[2]] - VertPos[F[0]]);
      N.Normalize();
      C.Dir.push_back(N);
      C.Seg.push_back({VertPos[a], VertPos[b]});
    }
  }

  // the numeric tolerance of the position tests (round-off: a fraction of
  // the size of the mesh, not a geometric threshold)
  static ScalarType PosEps(const std::vector<CoordType> &VertPos) {
    if (VertPos.empty())
      return 0;
    CoordType Mn = VertPos[0], Mx = VertPos[0];
    for (auto &p : VertPos) {
      Mn.X = std::min(Mn.X, p.X);
      Mn.Y = std::min(Mn.Y, p.Y);
      Mn.Z = std::min(Mn.Z, p.Z);
      Mx.X = std::max(Mx.X, p.X);
      Mx.Y = std::max(Mx.Y, p.Y);
      Mx.Z = std::max(Mx.Z, p.Z);
    }
    return (ScalarType)1e-9 * (Mx - Mn).Norm();
  }

  // p on the triangle T (on its plane and inside, within Eps)
  static bool OnTriangle(const CoordType &p, const std::array<CoordType, 3> &T,
                         const ScalarType Eps) {
    CoordType E1 = T[1] - T[0], E2 = T[2] - T[0];
    CoordType N = Geo::Cross(E1, E2);
    ScalarType A2 = N.Norm();
    if (A2 <= 0)
      return false;
    N = N / A2;
    if (std::fabs(Geo::Dot(p - T[0], N)) > Eps)
      return false;
    // barycentric coordinates (sub areas, signed by N)
    for (int i = 0; i < 3; i++) {
      const CoordType &P0 = T[i], &P1 = T[(i + 1) % 3];
      ScalarType Sub = Geo::Dot(Geo::Cross(P1 - P0, p - P0), N);
      // the distance from the edge line: Sub / |edge|
      ScalarType L = (P1 - P0).Norm();
      if ((L > 0) && (Sub / L < -Eps))
        return false;
    }
    return true;
  }

  // p on the segment S (within Eps)
  static bool OnSegment(const CoordType &p, const std::array<CoordType, 2> &S,
                        const ScalarType Eps) {
    CoordType D = S[1] - S[0];
    ScalarType L2 = Geo::Dot(D, D);
    if (L2 <= 0)
      return false;
    ScalarType t = Geo::Dot(p - S[0], D) / L2;
    ScalarType L = std::sqrt(L2);
    if ((t * L < -Eps) || ((t - 1) * L > Eps))
      return false;
    CoordType Q = S[0] + D * t;
    return (p - Q).Norm() <= Eps;
  }

  // for each face, the captured triangle it lies on (-1 none): a grid of
  // the triangles (cells of their mean size), the face found by its
  // centroid, then its three vertices tested
  static void FacesOnCaptured(const Captured &C,
                              const std::vector<std::vector<int>> &TetraInternalFaces,
                              const std::vector<CoordType> &VertPos,
                              std::vector<int> &TriOfFace) {
    TriOfFace.assign(TetraInternalFaces.size(), -1);
    if (C.Tri.empty())
      return;
    const ScalarType Eps = PosEps(VertPos);
    ScalarType H = 0;
    for (auto &T : C.Tri)
      H += (T[0] - T[1]).Norm() + (T[1] - T[2]).Norm() + (T[2] - T[0]).Norm();
    H /= (ScalarType)(3 * C.Tri.size());
    if (H <= 0)
      return;
    auto Cell = [&](ScalarType x) { return (long long)std::floor(x / H); };
    std::map<std::array<long long, 3>, std::vector<int>> Grid;
    for (size_t t = 0; t < C.Tri.size(); t++) {
      CoordType Mn = C.Tri[t][0], Mx = C.Tri[t][0];
      for (int i = 1; i < 3; i++) {
        Mn.X = std::min(Mn.X, C.Tri[t][i].X);
        Mn.Y = std::min(Mn.Y, C.Tri[t][i].Y);
        Mn.Z = std::min(Mn.Z, C.Tri[t][i].Z);
        Mx.X = std::max(Mx.X, C.Tri[t][i].X);
        Mx.Y = std::max(Mx.Y, C.Tri[t][i].Y);
        Mx.Z = std::max(Mx.Z, C.Tri[t][i].Z);
      }
      for (long long x = Cell(Mn.X - Eps); x <= Cell(Mx.X + Eps); x++)
        for (long long y = Cell(Mn.Y - Eps); y <= Cell(Mx.Y + Eps); y++)
          for (long long z = Cell(Mn.Z - Eps); z <= Cell(Mx.Z + Eps); z++)
            Grid[{x, y, z}].push_back((int)t);
    }
    for (size_t f = 0; f < TetraInternalFaces.size(); f++) {
      const std::vector<int> &F = TetraInternalFaces[f];
      CoordType B(0, 0, 0);
      for (int v : F)
        B += VertPos[v];
      B = B / (ScalarType)F.size();
      auto It = Grid.find({Cell(B.X), Cell(B.Y), Cell(B.Z)});
      if (It == Grid.end())
        continue;
      for (int t : It->second) {
        bool On = true;
        for (int v : F)
          if (!OnTriangle(VertPos[v], C.Tri[t], Eps)) {
            On = false;
            break;
          }
        if (On) {
          TriOfFace[f] = t;
          break;
        }
      }
    }
  }

  // THE FOILS on the new mesh: each new face on an old foil face gets the
  // task of that face, on the node of its frame closest to the old
  // direction. NumNodes: the nodes of the new graph. Returns the faces
  // transferred
  static int TransferFoils(const Captured &C,
                           const std::vector<std::vector<int>> &TetraInternalFaces,
                           const std::vector<CoordType> &VertPos,
                           const std::vector<FrameType> &FacesFrameField,
                           const size_t NumNodes, std::vector<int> &FoilOfNode) {
    FoilOfNode.assign(NumNodes, 0);
    std::vector<int> TriOfFace;
    FacesOnCaptured(C, TetraInternalFaces, VertPos, TriOfFace);
    int Num = 0;
    for (size_t f = 0; f < TriOfFace.size(); f++) {
      int t = TriOfFace[f];
      if (t < 0)
        continue;
      int Best = 0;
      ScalarType BestD = -1;
      for (int k = 0; k < 3; k++) {
        CoordType D = FacesFrameField[f].GetDirection(k);
        D.Normalize();
        ScalarType Dt = std::fabs(Geo::Dot(D, C.Dir[t]));
        if (Dt > BestD) {
          BestD = Dt;
          Best = k;
        }
      }
      int n = Field::FrameFieldM3Graph::NodeOfElemDir((int)f, Best);
      if ((n >= 0) && (n < (int)NumNodes)) {
        FoilOfNode[n] = C.Label[t];
        Num++;
      }
    }
    std::cout << "** Foils transferred by position: " << C.Tri.size()
              << " old faces -> " << Num << " new faces" << std::endl;
    return Num;
  }

  // THE CHAINS on the new graph: each new concave node goes to the old
  // concave node whose concave edge contains its concave edge and whose
  // face plane is the closest (the two sides of an edge are two planes).
  // OldToNew: the new labels of each old label
  static void MapChains(const Captured &C,
                        const Geo::LabelNeighOrientedGraph<ScalarType> &G,
                        const std::vector<std::vector<int>> &TetraInternalFaces,
                        const std::vector<CoordType> &VertPos,
                        const std::set<EdgeType> &ConcaveE,
                        std::map<int, std::set<int>> &OldToNew) {
    OldToNew.clear();
    Captured NewC;
    CaptureConcave(G, TetraInternalFaces, VertPos, ConcaveE, NewC);
    const ScalarType Eps = PosEps(VertPos);
    int NumLost = 0;
    for (size_t i = 0; i < NewC.Tri.size(); i++) {
      int Best = -1;
      ScalarType BestD = -1;
      for (size_t j = 0; j < C.Seg.size(); j++) {
        if (!OnSegment(NewC.Seg[i][0], C.Seg[j], Eps) ||
            !OnSegment(NewC.Seg[i][1], C.Seg[j], Eps))
          continue;
        ScalarType Dt = std::fabs(Geo::Dot(NewC.Dir[i], C.Dir[j]));
        if (Dt > BestD) {
          BestD = Dt;
          Best = (int)j;
        }
      }
      if (Best < 0) {
        NumLost++;
        continue;
      }
      OldToNew[C.Label[Best]].insert(NewC.Label[i]);
    }
    std::cout << "** Concave chains mapped by position: " << OldToNew.size()
              << " old chains, " << NumLost << " new concave nodes not found"
              << std::endl;
  }

  // THE EDGES on the new mesh (old vertex indices kept, new vertices on the
  // old edges): an old edge still there, or its pieces through the new
  // vertices on it. Tetra: the new mesh
  static void MapEdges(const std::set<EdgeType> &OldE,
                       const std::vector<std::vector<int>> &Tetra,
                       const std::vector<CoordType> &VertPos,
                       std::set<EdgeType> &NewE) {
    NewE.clear();
    std::map<int, std::set<int>> Adj;
    for (auto &T : Tetra)
      for (size_t i = 0; i < T.size(); i++)
        for (size_t j = 0; j < T.size(); j++)
          if (i != j)
            Adj[T[i]].insert(T[j]);
    const ScalarType Eps = PosEps(VertPos);
    for (auto &E : OldE) {
      std::vector<EdgeType> Stack(1, E);
      int Guard = 0;
      while (!Stack.empty() && (Guard++ < 1000)) {
        EdgeType S = Stack.back();
        Stack.pop_back();
        int a = S.first, b = S.second;
        if ((Adj.count(a) > 0) && (Adj[a].count(b) > 0)) {
          NewE.insert(EdgeType(std::min(a, b), std::max(a, b)));
          continue;
        }
        // the neighbour of a on the segment closest to a
        std::array<CoordType, 2> Seg = {VertPos[a], VertPos[b]};
        int m = -1;
        ScalarType BestL = 0;
        if (Adj.count(a) > 0)
          for (int w : Adj[a]) {
            if ((w == b) || !OnSegment(VertPos[w], Seg, Eps))
              continue;
            ScalarType L = (VertPos[w] - VertPos[a]).Norm();
            if ((m < 0) || (L < BestL)) {
              m = w;
              BestL = L;
            }
          }
        if (m < 0)
          continue;
        Stack.push_back(EdgeType(a, m));
        Stack.push_back(EdgeType(m, b));
      }
    }
  }

  // ------------------------------------------------------------------------
  // REFINE + UNTANGLE: the stars of the contact vertices refined, the graph
  // built again, everything found again by position, then the untangle in
  // a BUBBLE around the contacts (each foil fixed elsewhere)
  // ------------------------------------------------------------------------

  // the mesh and the graph (references: their content changes with the
  // rebuild)
  struct MeshRefs {
    const std::vector<std::vector<int>> &TetraInternalFaces;
    const std::vector<CoordType> &VertPos;
    const std::vector<FrameType> &FacesFrameField;
    // (not const: the geometric moves keep it coherent with the foils)
    Geo::LabelNeighOrientedGraph<ScalarType> &G;
    const std::vector<std::vector<int>> &Tetra;
  };
  // the concave edges of the tet mesh (current)
  typedef std::function<void(std::set<EdgeType> &)> ConcaveFn;
  // the refinement around the vertices and the graph built again (returns
  // the split edges, 0: nothing changed)
  typedef std::function<int(const std::set<int> &)> RebuildFn;
  // after the rebuild and the remap (the caller updates its own data)
  typedef std::function<void()> AfterFn;
  // the split of the given edges and the graph built again (returns the
  // split edges, 0: nothing changed)
  typedef std::function<int(const std::set<EdgeType> &)> RebuildEdgesFn;
  // a refinement (with the graph built again), whatever it is
  typedef std::function<int()> RefineFn;

  // REFINE AND TRANSFER: what refers to the old graph captured by position
  // (the foils, the concave chains), the mesh refined and the graph built
  // again (Refine: e.g. the stars of some vertices), then the foils,
  // the chains of the tasks (TaskChains, ChainLists) and the edge sets
  // (EdgeSets) found again on the new mesh. NewConcaveE: the concave edges
  // of the new mesh. False if nothing was refined (nothing changed)
  static bool RefineAtAndTransfer(
      const RefineFn &Refine, std::vector<int> &FoilOfNode,
      std::vector<std::vector<int>> &TaskChains,
      std::vector<std::vector<int> *> &ChainLists,
      std::vector<std::set<EdgeType> *> &EdgeSets, const MeshRefs &M,
      const ConcaveFn &Concave, std::set<EdgeType> &NewConcaveE) {
    std::set<EdgeType> ConcaveE;
    Concave(ConcaveE);
    // what refers to the old graph, by position
    Captured OldFoils, OldConcave;
    CaptureFoils(FoilOfNode, M.TetraInternalFaces, M.VertPos,
                 M.FacesFrameField, OldFoils);
    CaptureConcave(M.G, M.TetraInternalFaces, M.VertPos, ConcaveE,
                   OldConcave);
    // the refinement and the new graph
    if (Refine() == 0)
      return false;
    Concave(NewConcaveE);
    // the foils, the chains, the edges
    TransferFoils(OldFoils, M.TetraInternalFaces, M.VertPos,
                  M.FacesFrameField, M.G.NumNodes(), FoilOfNode);
    std::map<int, std::set<int>> OldToNew;
    MapChains(OldConcave, M.G, M.TetraInternalFaces, M.VertPos, NewConcaveE,
              OldToNew);
    std::vector<std::vector<int> *> AllChains = ChainLists;
    for (auto &TC : TaskChains)
      AllChains.push_back(&TC);
    for (auto *L : AllChains) {
      std::set<int> New;
      for (int c : *L) {
        auto It = OldToNew.find(c);
        if (It != OldToNew.end())
          New.insert(It->second.begin(), It->second.end());
      }
      L->assign(New.begin(), New.end());
    }
    for (auto *ES : EdgeSets) {
      std::set<EdgeType> New;
      MapEdges(*ES, M.Tetra, M.VertPos, New);
      ES->swap(New);
    }
    return true;
  }

  // CLOSE FOILS (as the internal edges between two surface vertices of the
  // initial mesh): the edges of the tet mesh not on a foil joining two
  // vertices of foils (two foils or the same one): one edge apart, no room
  // between them. Not at the crossings: a vertex where foil faces of
  // different directions meet (the direction of one, carried to the other
  // by FollowDirection, is not its direction: orthogonal crossings,
  // concave corners) is not counted, as the concave vertices for the
  // initial mesh. Tangent: only where the two foils are tangent (the same
  // direction carried from one face to the other). Edges: the edges
  // (sorted). Returns their number
  // THE EDGES BETWEEN DIFFERENT FOILS: an edge of the tet mesh that is not
  // a foil edge, from a vertex of one foil to a vertex of ANOTHER foil (also
  // where more foils touch): split, or the smoothing pulls the two foils
  // together along it. Edges: those edges; returns their number
  static int InterFoilEdges(const std::vector<int> &FoilOfNode,
                            const MeshRefs &M, std::set<EdgeType> &Edges) {
    Edges.clear();
    std::map<int, std::set<int>> VertFoils;
    std::set<EdgeType> FoilE;
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      if (FoilOfNode[n] <= 0)
        continue;
      const std::vector<int> &F =
          M.TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode((int)n)];
      for (size_t k = 0; k < F.size(); k++) {
        VertFoils[F[k]].insert(FoilOfNode[n]);
        int a = F[k], b = F[(k + 1) % F.size()];
        FoilE.insert(EdgeType(std::min(a, b), std::max(a, b)));
      }
    }
    for (auto &T : M.Tetra)
      for (size_t i = 0; i < T.size(); i++)
        for (size_t j = i + 1; j < T.size(); j++) {
          EdgeType E(std::min(T[i], T[j]), std::max(T[i], T[j]));
          if ((FoilE.count(E) > 0) || (Edges.count(E) > 0))
            continue;
          auto ItA = VertFoils.find(E.first);
          auto ItB = VertFoils.find(E.second);
          if ((ItA == VertFoils.end()) || (ItB == VertFoils.end()))
            continue;
          // a foil at one end different from a foil at the other end
          bool Diff = false;
          for (int a : ItA->second)
            for (int b : ItB->second)
              Diff = Diff || (a != b);
          if (Diff)
            Edges.insert(E);
        }
    return (int)Edges.size();
  }

  static int CloseFoilEdges(const std::vector<int> &FoilOfNode,
                            const MeshRefs &M, std::set<EdgeType> &Edges,
                            const bool Tangent = false) {
    Edges.clear();
    // vertex -> the foil nodes (face, direction) around it; the foil edges
    std::map<int, std::vector<std::pair<int, int>>> VertFoilNodes;
    std::set<EdgeType> FoilE;
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      if (FoilOfNode[n] <= 0)
        continue;
      int f = Field::FrameFieldM3Graph::ElemOfNode((int)n);
      int d = -1;
      for (int k = 0; k < 3; k++)
        if (Field::FrameFieldM3Graph::NodeOfElemDir(f, k) == (int)n)
          d = k;
      if (d < 0)
        continue;
      const std::vector<int> &F = M.TetraInternalFaces[f];
      for (size_t k = 0; k < F.size(); k++) {
        VertFoilNodes[F[k]].push_back(std::make_pair(f, d));
        int a = F[k], b = F[(k + 1) % F.size()];
        FoilE.insert(EdgeType(std::min(a, b), std::max(a, b)));
      }
    }
    // the same direction of two foil faces (carried from B to A)
    auto SameDir = [&](const std::pair<int, int> &A,
                       const std::pair<int, int> &B) {
      if (A.first == B.first)
        return A.second == B.second;
      return (M.FacesFrameField[A.first].FollowDirection(
                  M.FacesFrameField[B.first], B.second) %
              3) == A.second;
    };
    // the crossing vertices: foil faces of different directions
    std::set<int> CrossV;
    for (auto &VN : VertFoilNodes) {
      bool Cross = false;
      for (size_t a = 0; (a < VN.second.size()) && !Cross; a++)
        for (size_t b = a + 1; (b < VN.second.size()) && !Cross; b++)
          Cross = !SameDir(VN.second[a], VN.second[b]);
      if (Cross)
        CrossV.insert(VN.first);
    }
    for (auto &T : M.Tetra)
      for (size_t i = 0; i < T.size(); i++)
        for (size_t j = i + 1; j < T.size(); j++) {
          EdgeType E(std::min(T[i], T[j]), std::max(T[i], T[j]));
          if ((FoilE.count(E) > 0) || (Edges.count(E) > 0))
            continue;
          if ((CrossV.count(E.first) > 0) || (CrossV.count(E.second) > 0))
            continue;
          auto ItA = VertFoilNodes.find(E.first);
          auto ItB = VertFoilNodes.find(E.second);
          if ((ItA == VertFoilNodes.end()) || (ItB == VertFoilNodes.end()))
            continue;
          bool Ok = !Tangent;
          for (size_t a = 0; (a < ItA->second.size()) && !Ok; a++)
            for (size_t b = 0; (b < ItB->second.size()) && !Ok; b++)
              Ok = SameDir(ItA->second[a], ItB->second[b]);
          if (Ok)
            Edges.insert(E);
        }
    std::cout << "Close foils: " << Edges.size()
              << " edges between foil vertices (not foil edges), "
              << CrossV.size() << " crossing vertices skipped" << std::endl;
    return (int)Edges.size();
  }

  // REFINE AROUND THE FOILS (more freedom for the next traces).
  // TangentOnly (only the close foils): the edges between two foil
  // vertices that are not foil edges (CloseFoilEdges, as for the surface
  // of the initial mesh) split (RebuildE). Otherwise: the stars
  // of the vertices of the foils, plus Rings - 1 rings of vertices around,
  // refined (Rebuild). Everything found again by position
  // (RefineAtAndTransfer); After: the caller updates its data. Returns the
  // number of edges / vertices refined (0: nothing done)
  static int RefineAroundFoils(
      std::vector<int> &FoilOfNode, std::vector<std::vector<int>> &TaskChains,
      std::vector<std::vector<int> *> &ChainLists,
      std::vector<std::set<EdgeType> *> &EdgeSets, const MeshRefs &M,
      const ConcaveFn &Concave, const RebuildFn &Rebuild,
      const RebuildEdgesFn &RebuildE, const AfterFn &After,
      const bool TangentOnly = true, const int Rings = 1,
      // the edges between DIFFERENT foils (InterFoilEdges) instead
      const bool BetweenFoils = false) {
    std::set<EdgeType> NewConcaveE;
    // if (TangentOnly) {
    if (TangentOnly || BetweenFoils) {
      std::set<EdgeType> Edges;
      // CloseFoilEdges(FoilOfNode, M, Edges);
      if (BetweenFoils)
        InterFoilEdges(FoilOfNode, M, Edges);
      else
        CloseFoilEdges(FoilOfNode, M, Edges);
      std::cout << "** Refine around the foils: " << Edges.size()
                << (BetweenFoils ? " edges between different foils"
                                 : " edges between close foils")
                << std::endl;
      if (Edges.empty())
        return 0;
      if (!RefineAtAndTransfer([&]() { return RebuildE(Edges); }, FoilOfNode,
                               TaskChains, ChainLists, EdgeSets, M, Concave,
                               NewConcaveE))
        return 0;
      After();
      return (int)Edges.size();
    }
    std::set<int> Verts;
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      if (FoilOfNode[n] <= 0)
        continue;
      for (int v :
           M.TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode((int)n)])
        Verts.insert(v);
    }
    // more rings: the vertices of the tetras around
    for (int r = 1; r < Rings; r++) {
      std::set<int> Next = Verts;
      for (auto &T : M.Tetra) {
        bool In = false;
        for (int v : T)
          In |= (Verts.count(v) > 0);
        if (In)
          Next.insert(T.begin(), T.end());
      }
      Verts.swap(Next);
    }
    std::cout << "** Refine around the foils: " << Verts.size()
              << " vertices (" << Rings << " rings)" << std::endl;
    if (Verts.empty())
      return 0;
    if (!RefineAtAndTransfer([&]() { return Rebuild(Verts); }, FoilOfNode,
                             TaskChains, ChainLists, EdgeSets, M, Concave,
                             NewConcaveE))
      return 0;
    After();
    return (int)Verts.size();
  }

  // FoilOfNode: the task of each node (remapped); TaskChains: the chains of
  // each task (remapped); ChainLists / EdgeSets: other lists of chains /
  // sets of edges of the caller (remapped)
  static Result RefineAndUntangle(
      std::vector<int> &FoilOfNode, std::vector<std::vector<int>> &TaskChains,
      std::vector<std::vector<int> *> &ChainLists,
      std::vector<std::set<EdgeType> *> &EdgeSets, const MeshRefs &M,
      const ConcaveFn &Concave, const Param &P, const RebuildFn &Rebuild,
      const AfterFn &After, TraceFn Trace) {
    Result R;
    std::set<EdgeType> ConcaveE;
    Concave(ConcaveE);
    // the contacts (all the rules: to count them and where to refine)
    Param CP = P;
    CP.ForceManifold = true;
    CP.ReserveConcave = true;
    CP.ArcTangent = true;
    CP.VertexTangent = true;
    CP.PointContacts = true;
    // the surface edges (old mesh)
    std::set<EdgeType> SurfE;
    SurfaceEdges(M.Tetra, SurfE);
    // the contacts before (on the old mesh)
    R.Before = CountContacts(FoilOfNode, TaskChains, M.TetraInternalFaces,
                             M.FacesFrameField, M.G, ConcaveE, CP, &SurfE);
    std::set<int> ContactV;
    AllContactVertices(FoilOfNode, TaskChains, M.TetraInternalFaces,
                       M.FacesFrameField, M.G, ConcaveE, CP, ContactV,
                       &SurfE);
    std::cout << "** Refine + untangle: " << ContactV.size()
              << " contact vertices" << std::endl;
    if (ContactV.empty())
      return R;
    // the refinement at the contacts, everything found again by position
    std::set<EdgeType> NewConcaveE;
    if (!RefineAtAndTransfer([&]() { return Rebuild(ContactV); }, FoilOfNode,
                             TaskChains, ChainLists, EdgeSets, M, Concave,
                             NewConcaveE))
      return R;
    // GEOMETRIC: only the local moves at the refined vertices (old indices
    // kept), NO SOLVER; the graph kept coherent: before After (the caller
    // takes the graph)
    std::set<EdgeType> NewSurfE;
    SurfaceEdges(M.Tetra, NewSurfE);
    if (P.Geometric) {
      // int NumMoves =
      //     GeometricMoves(FoilOfNode, ContactV, M, NewConcaveE, P.EdgeMoves);
      // (the switch edges of the foils moved along)
      int NumMoves = GeometricMoves(FoilOfNode, ContactV, M, NewConcaveE,
                                    P.EdgeMoves, &P.DevOfTask);
      After();
      // (the contacts right after the moves, before any bubble)
      {
        Result RM;
        RM.Before = R.Before;
        RM.After = CountContacts(FoilOfNode, TaskChains, M.TetraInternalFaces,
                                 M.FacesFrameField, M.G, NewConcaveE, CP,
                                 &NewSurfE);
        RM.NumReplaced = NumMoves;
        std::cout << "** After the topological moves (before the bubbles):"
                  << std::endl;
        PrintSummary(RM);
      }
      // the SHARED SURFACE EDGES left (not a cap: the border of a foil must
      // slide on the surface): traced again in the bubble, only those foils,
      // the edge and the tangent nodes forbidden
      std::set<EdgeType> Shared;
      SharedSurfaceEdges(FoilOfNode, M.TetraInternalFaces, NewSurfE,
                         NewConcaveE, Shared);
      std::cout << "** Shared surface edges after the moves: " << Shared.size()
                << "; the foils still with a problem traced again in the "
                   "bubbles"
                << std::endl;
      Result RB;
      // (all the foils still with a problem: the shared surface edges and
      // the contacts the moves could not remove)
      if (P.EdgeBubble) {
        Param BP = P;
        BP.Bubble = true;
        // BP.OnlySharedSurfE = true;
        BP.OnlySharedSurfE = false;
        // (the shared surface edges: each forbidden to the foil traced
        // again, all the faces on it)
        BP.SurfaceEdgeOnce = true;
        RB = Run(FoilOfNode, TaskChains, M.TetraInternalFaces,
                 M.FacesFrameField, M.G, NewConcaveE, BP, Trace, nullptr,
                 &NewSurfE);
      }
      R.NumReplaced = NumMoves + RB.NumReplaced;
      R.NumKept = RB.NumKept;
      R.Passes = 1 + RB.Passes;
      R.After = CountContacts(FoilOfNode, TaskChains, M.TetraInternalFaces,
                              M.FacesFrameField, M.G, NewConcaveE, CP,
                              &NewSurfE);
      R.NumStillBad = R.After.NumFoils;
      return R;
    }
    After();
    // else the untangle in the bubbles (solver), the surface edges too
    Param BP = P;
    BP.Bubble = true;
    Result RB = Run(FoilOfNode, TaskChains, M.TetraInternalFaces,
                    M.FacesFrameField, M.G, NewConcaveE, BP, Trace, nullptr,
                    &NewSurfE);
    RB.Before = R.Before;
    RB.After = CountContacts(FoilOfNode, TaskChains, M.TetraInternalFaces,
                             M.FacesFrameField, M.G, NewConcaveE, CP,
                             &NewSurfE);
    return RB;
  }

  // ------------------------------------------------------------------------
  // GEOMETRIC MOVES: after the refinement of the star of a contact vertex v
  // every tetra around v is a CORNER tetra (v, ma, mb, mc), the m the
  // midpoints of the edges of v, and its face (ma, mb, mc) cuts the corner
  // of v. A foil k through v (its FAN: its faces containing v) splits the
  // tetras around v in two SIDES; on the side where no other foil is, the
  // corner faces of the tetras make a CAP with the same border as the fan:
  // the fan replaced by the cap, the foil does not touch v any more. The
  // nodes of the cap by the transport of the field from the fan. No solver
  // ------------------------------------------------------------------------

  // the foil faces: face -> (task, direction)
  static void FoilFaces(const std::vector<int> &FoilOfNode,
                        std::map<int, std::pair<int, int>> &FaceTask) {
    FaceTask.clear();
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      if (FoilOfNode[n] <= 0)
        continue;
      int f = Field::FrameFieldM3Graph::ElemOfNode((int)n);
      for (int d = 0; d < 3; d++)
        if (Field::FrameFieldM3Graph::NodeOfElemDir(f, d) == (int)n)
          FaceTask[f] = std::make_pair(FoilOfNode[n], d);
    }
  }

  // A MOVE of foil K off a SIMPLEX S (a vertex or an edge; topological):
  // its FAN (its faces containing S) splits the tetras around S in SIDES
  // (components of the tetras around S joined across the faces containing
  // S not in the fan); the CAP of a side: the faces of its tetras NOT
  // containing S (one per tetra around a vertex, two around an edge), not
  // the ones on the surface (the foil border lies there). Same border as
  // the fan (but on the surface): the fan out, the cap in, the foil does
  // not touch S any more. The nodes of the cap by the frame transport from
  // the fan face sharing an edge with it
  struct MoveRec {
    int K = -1;
    std::vector<int> S;
    std::vector<std::pair<int, int>> Fan; // (face, direction) removed
    std::vector<std::pair<int, int>> Cap; // (face, direction) added
  };

  // the foil faces through each vertex (kept along the moves)
  typedef std::map<int, std::set<int>> VertFoilFaces;

  // PLAN the move (nothing changed): TetsS, the tetras containing S;
  // SideChoice, the side (the smaller first; only the sides with no other
  // foil through S). Why (if not possible): 1 no fan, 2 not a star of
  // tetras, 3 the fan does not split the star in two (the foil ends at S),
  // 4 no such free side, 5 an empty cap, 6 a cap face of a foil, 7 the cap
  // would cross a foil
  static bool PlanMove(const int K, const std::vector<int> &S,
                       const int SideChoice,
                       const std::map<int, std::pair<int, int>> &FaceTask,
                       const VertFoilFaces &VF, const std::vector<int> &TetsS,
                       const MeshRefs &M,
                       const std::map<std::array<int, 3>, int> &FaceOf,
                       MoveRec &R, int &Why) {
    Why = 0;
    R = MoveRec();
    R.K = K;
    R.S = S;
    auto HasAll = [&](const std::vector<int> &F) {
      for (int x : S)
        if (std::find(F.begin(), F.end(), x) == F.end())
          return false;
      return true;
    };
    auto FaceId = [&](std::array<int, 3> T) {
      std::sort(T.begin(), T.end());
      auto It = FaceOf.find(T);
      return (It == FaceOf.end()) ? -1 : It->second;
    };
    std::set<int> Fan;
    auto ItV = VF.find(S[0]);
    if (ItV != VF.end())
      for (int f : ItV->second) {
        auto It = FaceTask.find(f);
        if ((It != FaceTask.end()) && (It->second.first == K) &&
            HasAll(M.TetraInternalFaces[f]))
          Fan.insert(f);
      }
    if (Fan.empty()) {
      Why = 1;
      return false;
    }
    // the faces of each tetra: containing S (to join the sides) or not
    // (the cap)
    std::map<int, std::vector<int>> TetsOfFace;
    std::vector<std::vector<std::array<int, 3>>> Outer(TetsS.size());
    for (size_t i = 0; i < TetsS.size(); i++) {
      const std::vector<int> &T = M.Tetra[TetsS[i]];
      if (T.size() != 4) {
        Why = 2;
        return false;
      }
      for (int f = 0; f < 4; f++) {
        std::array<int, 3> Fc;
        std::vector<int> Fv;
        int jj = 0;
        for (int k = 0; k < 4; k++)
          if (k != f) {
            Fc[jj++] = T[k];
            Fv.push_back(T[k]);
          }
        if (HasAll(Fv)) {
          int g = FaceId(Fc);
          if (g >= 0)
            TetsOfFace[g].push_back((int)i);
        } else
          Outer[i].push_back(Fc);
      }
    }
    std::vector<int> Par(TetsS.size());
    for (size_t i = 0; i < Par.size(); i++)
      Par[i] = (int)i;
    std::function<int(int)> Find = [&](int x) {
      while (Par[x] != x)
        x = Par[x] = Par[Par[x]];
      return x;
    };
    for (auto &TF : TetsOfFace) {
      if (Fan.count(TF.first) > 0)
        continue;
      for (size_t jj = 1; jj < TF.second.size(); jj++)
        Par[Find(TF.second[0])] = Find(TF.second[jj]);
    }
    std::map<int, std::vector<int>> Sides;
    for (size_t i = 0; i < TetsS.size(); i++)
      Sides[Find((int)i)].push_back((int)i);
    if (Sides.size() != 2) {
      Why = 3;
      return false;
    }
    // the sides with another foil through S: a cap there would cross it
    std::set<int> Busy;
    for (auto &TF : TetsOfFace) {
      auto It = FaceTask.find(TF.first);
      if ((It == FaceTask.end()) || (It->second.first == K))
        continue;
      for (int ii : TF.second)
        Busy.insert(Find(ii));
    }
    std::vector<int> Order;
    for (auto &Sd : Sides)
      if (Busy.count(Sd.first) == 0)
        Order.push_back(Sd.first);
    std::sort(Order.begin(), Order.end(), [&](int a, int b) {
      if (Sides[a].size() != Sides[b].size())
        return Sides[a].size() < Sides[b].size();
      return a < b;
    });
    if (SideChoice >= (int)Order.size()) {
      Why = 4;
      return false;
    }
    std::vector<int> Cap;
    for (int ii : Sides[Order[SideChoice]])
      for (auto &Fc : Outer[ii]) {
        int g = FaceId(Fc);
        // on the surface: around an EDGE the border lies there (skipped);
        // around a VERTEX the move is not done (as before)
        if (g < 0) {
          if (S.size() == 1) {
            Why = 5;
            return false;
          }
          continue;
        }
        if (FaceTask.count(g) > 0) {
          Why = 6;
          return false;
        }
        Cap.push_back(g);
      }
    if (Cap.empty()) {
      Why = 5;
      return false;
    }
    // NO NEW CROSSING: the inner edges of the cap (not on the border of the
    // fan: the fan edges not containing S) on no face of another foil
    {
      std::set<EdgeType> Border;
      for (int f : Fan) {
        const std::vector<int> &F = M.TetraInternalFaces[f];
        for (size_t jj = 0; jj < F.size(); jj++) {
          int a = F[jj], b = F[(jj + 1) % F.size()];
          if (!HasAll({a, b}))
            Border.insert(EdgeType(std::min(a, b), std::max(a, b)));
        }
      }
      for (int g : Cap) {
        const std::vector<int> &G = M.TetraInternalFaces[g];
        for (size_t jj = 0; jj < G.size(); jj++) {
          int a = G[jj], b = G[(jj + 1) % G.size()];
          EdgeType E(std::min(a, b), std::max(a, b));
          if (Border.count(E) > 0)
            continue;
          auto ItA = VF.find(a);
          if (ItA == VF.end())
            continue;
          for (int f : ItA->second) {
            auto It = FaceTask.find(f);
            if ((It == FaceTask.end()) || (It->second.first == K))
              continue;
            for (int w : M.TetraInternalFaces[f])
              if (w == b) {
                Why = 7;
                return false;
              }
          }
        }
      }
    }
    const int F0 = *Fan.begin();
    for (int f : Fan)
      R.Fan.push_back(std::make_pair(f, FaceTask.at(f).second));
    for (int g : Cap) {
      int Ref = F0;
      const std::vector<int> &G = M.TetraInternalFaces[g];
      for (int f : Fan) {
        int Shared = 0;
        for (int w : M.TetraInternalFaces[f])
          for (int x : G)
            Shared += (w == x) ? 1 : 0;
        if (Shared == 2) {
          Ref = f;
          break;
        }
      }
      int dg = M.FacesFrameField[g].FollowDirection(M.FacesFrameField[Ref],
                                                    FaceTask.at(Ref).second) %
               3;
      R.Cap.push_back(std::make_pair(g, dg));
    }
    return true;
  }

  // APPLY / UNDO a planned move (FoilOfNode, FaceTask, VF updated)
  static void ApplyMove(const MoveRec &R, const bool Undo,
                        std::vector<int> &FoilOfNode,
                        std::map<int, std::pair<int, int>> &FaceTask,
                        VertFoilFaces &VF, const MeshRefs &M) {
    const std::vector<std::pair<int, int>> &Out = Undo ? R.Cap : R.Fan;
    const std::vector<std::pair<int, int>> &In = Undo ? R.Fan : R.Cap;
    for (auto &FD : Out) {
      int n = Field::FrameFieldM3Graph::NodeOfElemDir(FD.first, FD.second);
      if ((n >= 0) && (n < (int)FoilOfNode.size()))
        FoilOfNode[n] = 0;
      FaceTask.erase(FD.first);
      for (int w : M.TetraInternalFaces[FD.first])
        VF[w].erase(FD.first);
    }
    for (auto &FD : In) {
      int n = Field::FrameFieldM3Graph::NodeOfElemDir(FD.first, FD.second);
      if ((n >= 0) && (n < (int)FoilOfNode.size()))
        FoilOfNode[n] = R.K;
      FaceTask[FD.first] = std::make_pair(R.K, FD.second);
      for (int w : M.TetraInternalFaces[FD.first])
        VF[w].insert(FD.first);
    }
  }

  // THE SWITCH EDGES CARRIED ALONG a move (R applied): the switch edges of
  // the foil touching S removed; the line through S (two ends outside S)
  // reconnected by the shortest path on the edges of the cap (its border
  // is the border of the fan, so the ends are on it); a line ending in S
  // just ends at its outside end
  static void MoveSwitchEdges(const MoveRec &R, const MeshRefs &M,
                              std::set<EdgeType> &Dev, int &NumMoved,
                              int &NumLost) {
    std::set<int> SS(R.S.begin(), R.S.end());
    std::vector<int> Out;
    bool Any = false;
    for (auto It = Dev.begin(); It != Dev.end();) {
      bool A = SS.count(It->first) > 0, B = SS.count(It->second) > 0;
      if (!A && !B) {
        ++It;
        continue;
      }
      Any = true;
      if (!A)
        Out.push_back(It->first);
      if (!B)
        Out.push_back(It->second);
      It = Dev.erase(It);
    }
    if (!Any)
      return;
    std::sort(Out.begin(), Out.end());
    Out.erase(std::unique(Out.begin(), Out.end()), Out.end());
    // the edges of the cap
    std::map<int, std::set<int>> Adj;
    for (auto &FD : R.Cap) {
      const std::vector<int> &F = M.TetraInternalFaces[FD.first];
      for (size_t j = 0; j < F.size(); j++) {
        int a = F[j], b = F[(j + 1) % F.size()];
        Adj[a].insert(b);
        Adj[b].insert(a);
      }
    }
    // the ends two by two (one line through S: two ends)
    for (size_t k = 0; k + 1 < Out.size(); k += 2) {
      int x = Out[k], y = Out[k + 1];
      std::map<int, int> Father;
      std::vector<int> Queue(1, x);
      Father[x] = x;
      for (size_t q = 0; (q < Queue.size()) && (Father.count(y) == 0); q++) {
        int u = Queue[q];
        auto It = Adj.find(u);
        if (It == Adj.end())
          continue;
        for (int w : It->second)
          if (Father.count(w) == 0) {
            Father[w] = u;
            Queue.push_back(w);
          }
      }
      if (Father.count(y) == 0) {
        NumLost++;
        continue;
      }
      for (int u = y; u != x; u = Father[u])
        Dev.insert(EdgeType(std::min(u, Father[u]), std::max(u, Father[u])));
      NumMoved++;
    }
  }

  // THE GRAPH COHERENT with a foil around the faces Faces (e.g. a cap): their
  // nodes enabled, and between each of them and the faces of the same foil
  // sharing an edge the arcs (both ways, label: the edge in the face)
  // added or enabled. Returns the arcs added
  static int ConnectFoilFaces(const std::vector<int> &Faces, const int K,
                              const std::map<int, std::pair<int, int>> &FaceTask,
                              const MeshRefs &M) {
    Geo::LabelNeighOrientedGraph<ScalarType> &G = M.G;
    auto LabelOf = [&](int f, int a, int b) {
      const std::vector<int> &F = M.TetraInternalFaces[f];
      for (int j = 0; j < (int)F.size(); j++) {
        int x = F[j], y = F[(j + 1) % F.size()];
        if (((x == a) && (y == b)) || ((x == b) && (y == a)))
          return j;
      }
      return -1;
    };
    auto NodeOfFace = [&](int f) {
      auto It = FaceTask.find(f);
      return Field::FrameFieldM3Graph::NodeOfElemDir(f, It->second.second);
    };
    // the faces of the foil by edge
    std::map<EdgeType, std::vector<int>> EdgeFaces;
    for (auto &FT : FaceTask) {
      if (FT.second.first != K)
        continue;
      const std::vector<int> &F = M.TetraInternalFaces[FT.first];
      for (size_t j = 0; j < F.size(); j++) {
        int a = F[j], b = F[(j + 1) % F.size()];
        EdgeFaces[EdgeType(std::min(a, b), std::max(a, b))].push_back(FT.first);
      }
    }
    auto Link = [&](int n0, int l0, int n1) {
      if ((l0 < 0) || (n0 < 0) || (n1 < 0))
        return 0;
      if (l0 < (int)G.N[n0].size())
        for (auto &A : G.N[n0][l0])
          if (A.N == n1) {
            A.Enabled = true;
            return 0;
          }
      G.AddNeighbour(n0, n1, l0, (ScalarType)1, true, false);
      return 1;
    };
    int NumAdded = 0;
    for (int g : Faces) {
      if (FaceTask.count(g) == 0)
        continue;
      int ng = NodeOfFace(g);
      if (!G.IsEnabled(ng))
        G.EnableNode(ng);
      const std::vector<int> &Fg = M.TetraInternalFaces[g];
      for (size_t j = 0; j < Fg.size(); j++) {
        int a = Fg[j], b = Fg[(j + 1) % Fg.size()];
        auto It = EdgeFaces.find(EdgeType(std::min(a, b), std::max(a, b)));
        if (It == EdgeFaces.end())
          continue;
        for (int f : It->second) {
          if (f == g)
            continue;
          int nf = NodeOfFace(f);
          if (!G.IsEnabled(nf))
            G.EnableNode(nf);
          NumAdded += Link(ng, (int)j, nf);
          NumAdded += Link(nf, LabelOf(f, a, b), ng);
        }
      }
    }
    return NumAdded;
  }

  // GEOMETRIC (TOPOLOGICAL) MOVES, GREEDY. PROBLEMS:
  // - a VERTEX where two foils touch without a shared edge through it
  //   (point contact) or with the same M3 direction (tangent, also with a
  //   shared edge); not at the vertices of the concave edges;
  // - a SURFACE EDGE (not concave) of two or more foils (a surface edge is
  //   the border of one foil only).
  // Every move (simplex: the vertex or the edge, a foil there, a side) has
  // a GAIN: the problems removed around the simplex (the only place it
  // changes). The moves with a positive gain on a HEAP, the best first (its
  // gain checked again when taken: things change); after a move the new
  // candidates around it pushed. Verts: where to start (the refined contact
  // vertices; all the problems are taken anyway). Returns the moves done
  static int GeometricMoves(std::vector<int> &FoilOfNode,
                            const std::set<int> &Verts, const MeshRefs &M,
                            const std::set<EdgeType> &ConcaveE,
                            const bool EdgeMoves = false,
                            const std::vector<std::set<EdgeType> *> *DevOfTask =
                                nullptr) {
    (void)Verts;
    int NumDevMoved = 0, NumDevLost = 0;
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
    std::set<EdgeType> SurfE;
    SurfaceEdges(M.Tetra, SurfE);
    std::set<int> ConcV;
    for (auto &E : ConcaveE) {
      ConcV.insert(E.first);
      ConcV.insert(E.second);
    }
    std::map<int, std::pair<int, int>> FaceTask;
    FoilFaces(FoilOfNode, FaceTask);
    VertFoilFaces VF;
    for (auto &FT : FaceTask)
      for (int w : M.TetraInternalFaces[FT.first])
        VF[w].insert(FT.first);

    // the tetras around a simplex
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
    // the foils at v with the other vertices of their faces through v and
    // one face through v
    auto FoilsAt = [&](int v, std::map<int, std::set<int>> &EdgesAtV,
                       std::map<int, int> &FaceAtV) {
      EdgesAtV.clear();
      FaceAtV.clear();
      auto It = VF.find(v);
      if (It == VF.end())
        return;
      for (int f : It->second) {
        int t = FaceTask[f].first;
        FaceAtV[t] = f;
        for (int w : M.TetraInternalFaces[f])
          if (w != v)
            EdgesAtV[t].insert(w);
      }
    };
    // the foils on an edge
    auto FoilsOnE = [&](const EdgeType &E) {
      std::set<int> T;
      auto It = VF.find(E.first);
      if (It == VF.end())
        return T;
      for (int f : It->second)
        for (int w : M.TetraInternalFaces[f])
          if (w == E.second)
            T.insert(FaceTask[f].first);
      return T;
    };
    // a problem at the vertex v
    auto Bad = [&](int v) {
      if (ConcV.count(v) > 0)
        return false;
      std::map<int, std::set<int>> EdgesAtV;
      std::map<int, int> FaceAtV;
      FoilsAt(v, EdgesAtV, FaceAtV);
      for (auto I1 = EdgesAtV.begin(); I1 != EdgesAtV.end(); I1++)
        for (auto I2 = std::next(I1); I2 != EdgesAtV.end(); I2++) {
          bool Shared = false;
          for (int w : I1->second)
            if (I2->second.count(w) > 0)
              Shared = true;
          if (!Shared)
            return true;
          int f1 = FaceAtV[I1->first], f2 = FaceAtV[I2->first];
          int d1 = FaceTask[f1].second;
          int d2on1 = M.FacesFrameField[f1].FollowDirection(
                          M.FacesFrameField[f2], FaceTask[f2].second) %
                      3;
          if (d1 == d2on1)
            return true;
        }
      return false;
    };
    // a problem at the edge E (surface, not concave, two foils or more)
    // (always counted in the gain: a vertex move must not make new ones;
    // the moves off an edge only with EdgeMoves)
    // (an INTERNAL edge where two foils touch without crossing, see
    // TouchEdges: both ending there, an L; or two faces each, the other's on
    // the same side; or two sheets of the same foil, four faces)
    auto AngleAround = [&](const EdgeType &E, int v) {
      CoordType D = M.VertPos[E.second] - M.VertPos[E.first];
      D.Normalize();
      CoordType Ref = (std::fabs(D.X) < 0.9) ? CoordType(1, 0, 0)
                                             : CoordType(0, 1, 0);
      CoordType U = Ref - D * Geo::Dot(Ref, D);
      U.Normalize();
      CoordType W = Geo::Cross(D, U);
      CoordType R = M.VertPos[v] - M.VertPos[E.first];
      return std::atan2(Geo::Dot(R, W), Geo::Dot(R, U));
    };
    auto InArc = [](double a0, double a1, double b) {
      const double TwoPi = 2 * M_PI;
      auto Norm = [&](double x) {
        while (x < 0)
          x += TwoPi;
        while (x >= TwoPi)
          x -= TwoPi;
        return x;
      };
      return Norm(b - a0) < Norm(a1 - a0);
    };
    auto TouchAt = [&](const EdgeType &E) {
      auto It = VF.find(E.first);
      if (It == VF.end())
        return false;
      // the foil faces through E: (task, dir, third vertex)
      std::map<int, std::vector<std::array<int, 3>>> ByTask;
      for (int f : It->second) {
        const std::vector<int> &F = M.TetraInternalFaces[f];
        bool HasB = false;
        int Third = -1;
        for (int w : F) {
          if (w == E.second)
            HasB = true;
          else if (w != E.first)
            Third = w;
        }
        if (!HasB || (Third < 0) || (FaceTask.count(f) == 0))
          continue;
        ByTask[FaceTask[f].first].push_back({f, FaceTask[f].second, Third});
      }
      auto SameSide = [&](const std::array<int, 3> &A0,
                          const std::array<int, 3> &A1,
                          const std::array<int, 3> &B0,
                          const std::array<int, 3> &B1) {
        double a0 = AngleAround(E, A0[2]), a1 = AngleAround(E, A1[2]);
        return InArc(a0, a1, AngleAround(E, B0[2])) ==
               InArc(a0, a1, AngleAround(E, B1[2]));
      };
      std::vector<std::vector<std::array<int, 3>>> Sheets;
      for (auto &BT : ByTask) {
        if (BT.second.size() == 4) {
          // two sheets of the same foil: split by direction
          auto Same = [&](const std::array<int, 3> &A,
                          const std::array<int, 3> &B) {
            if (A[0] == B[0])
              return A[1] == B[1];
            return (M.FacesFrameField[A[0]].FollowDirection(
                        M.FacesFrameField[B[0]], B[1]) %
                    3) == A[1];
          };
          std::vector<std::array<int, 3>> S0(1, BT.second[0]), S1;
          for (int k = 1; k < 4; k++)
            (Same(BT.second[0], BT.second[k]) ? S0 : S1).push_back(
                BT.second[k]);
          if ((S0.size() == 2) && (S1.size() == 2)) {
            Sheets.push_back(S0);
            Sheets.push_back(S1);
          }
        } else
          Sheets.push_back(BT.second);
      }
      for (size_t i = 0; i < Sheets.size(); i++)
        for (size_t j = i + 1; j < Sheets.size(); j++) {
          const auto &A = Sheets[i], &B = Sheets[j];
          if ((A.size() == 1) && (B.size() == 1))
            return true;
          if ((A.size() == 2) && (B.size() == 2) &&
              SameSide(A[0], A[1], B[0], B[1]))
            return true;
        }
      return false;
    };
    // auto BadE = [&](const EdgeType &E) {
    //   if ((SurfE.count(E) == 0) || (ConcaveE.count(E) > 0))
    //     return false;
    //   return FoilsOnE(E).size() >= 2;
    // };
    auto BadE = [&](const EdgeType &E) {
      if (ConcaveE.count(E) > 0)
        return false;
      if (SurfE.count(E) > 0)
        return FoilsOnE(E).size() >= 2;
      return TouchAt(E);
    };
    // the vertices and the surface edges around a simplex
    auto Around = [&](const std::vector<int> &S, std::set<int> &AV,
                      std::set<EdgeType> &AE) {
      AV.clear();
      AE.clear();
      for (int t : TetsOf(S)) {
        const std::vector<int> &T = M.Tetra[t];
        for (int a = 0; a < 4; a++) {
          AV.insert(T[a]);
          for (int b = a + 1; b < 4; b++) {
            EdgeType E(std::min(T[a], T[b]), std::max(T[a], T[b]));
            // if (SurfE.count(E) > 0)
            //   AE.insert(E);
            // (all the edges: the internal ones where two foils touch too)
            AE.insert(E);
          }
        }
      }
    };
    auto Problems = [&](const std::set<int> &AV, const std::set<EdgeType> &AE) {
      int N = 0;
      for (int w : AV)
        N += Bad(w) ? 1 : 0;
      for (auto &E : AE)
        N += BadE(E) ? 1 : 0;
      return N;
    };
    // NON MANIFOLD spots of the foil K around a simplex (the vertices AV):
    // its edges with more than two of its faces, its vertices where its
    // faces through the vertex do not make one fan (their link: one path or
    // one cycle)
    auto NonManifoldK = [&](int K, const std::set<int> &AV) {
      int N = 0;
      std::map<EdgeType, int> EdgeCount;
      for (int w : AV) {
        auto It = VF.find(w);
        if (It == VF.end())
          continue;
        // the link of w in K: edges x-y of its faces (w, x, y)
        std::map<int, std::vector<int>> Link;
        for (int f : It->second) {
          if (FaceTask[f].first != K)
            continue;
          const std::vector<int> &F = M.TetraInternalFaces[f];
          std::vector<int> O;
          for (int x : F)
            if (x != w)
              O.push_back(x);
          if (O.size() != 2)
            continue;
          Link[O[0]].push_back(O[1]);
          Link[O[1]].push_back(O[0]);
          for (int x : O)
            EdgeCount[EdgeType(std::min(w, x), std::max(w, x))]++;
        }
        if (Link.empty())
          continue;
        bool Ok = true;
        for (auto &L : Link)
          if (L.second.size() > 2)
            Ok = false;
        // connected
        std::set<int> Seen;
        std::vector<int> Stack(1, Link.begin()->first);
        while (!Stack.empty()) {
          int x = Stack.back();
          Stack.pop_back();
          if (!Seen.insert(x).second)
            continue;
          for (int y : Link[x])
            Stack.push_back(y);
        }
        if (Seen.size() != Link.size())
          Ok = false;
        N += Ok ? 0 : 1;
      }
      // (each edge counted from its two ends: more than 2 faces -> > 4)
      for (auto &EC : EdgeCount)
        if (EC.second > 4)
          N++;
      return N;
    };
    // the gain of a planned move (applied and undone); a move making the
    // moved foil non manifold (more than it was) is never taken
    auto Gain = [&](const MoveRec &R) {
      std::set<int> AV;
      std::set<EdgeType> AE;
      Around(R.S, AV, AE);
      int Before = Problems(AV, AE);
      int NMBefore = NonManifoldK(R.K, AV);
      ApplyMove(R, false, FoilOfNode, FaceTask, VF, M);
      int After = Problems(AV, AE);
      int NMAfter = NonManifoldK(R.K, AV);
      ApplyMove(R, true, FoilOfNode, FaceTask, VF, M);
      if (NMAfter > NMBefore)
        return -1;
      return Before - After;
    };
    // the heap: (gain, a, b (-1: the vertex a), foil, side)
    typedef std::array<int, 5> Cand;
    std::priority_queue<Cand> Heap;
    auto PushFor = [&](const std::vector<int> &S, const std::set<int> &Foils) {
      std::vector<int> T = TetsOf(S);
      for (int K : Foils)
        for (int Side = 0; Side < 2; Side++) {
          MoveRec R;
          int Why = 0;
          if (!PlanMove(K, S, Side, FaceTask, VF, T, M, FaceOf, R, Why))
            continue;
          int G = Gain(R);
          if (G > 0)
            Heap.push({G, S[0], (S.size() > 1) ? S[1] : -1, K, Side});
        }
    };
    auto PushVertex = [&](int v) {
      if (!Bad(v))
        return;
      std::map<int, std::set<int>> EdgesAtV;
      std::map<int, int> FaceAtV;
      FoilsAt(v, EdgesAtV, FaceAtV);
      std::set<int> Foils;
      for (auto &E : EdgesAtV)
        Foils.insert(E.first);
      PushFor({v}, Foils);
    };
    auto PushEdge = [&](const EdgeType &E) {
      if (!EdgeMoves || !BadE(E))
        return;
      PushFor({E.first, E.second}, FoilsOnE(E));
    };
    // all the problems
    int BeforeV = 0, BeforeE = 0;
    for (auto &VFI : VF)
      if (!VFI.second.empty() && Bad(VFI.first)) {
        BeforeV++;
        PushVertex(VFI.first);
      }
    // (the surface edges and the internal edges of the foils)
    std::set<EdgeType> CandE = SurfE;
    for (auto &FT : FaceTask) {
      const std::vector<int> &F = M.TetraInternalFaces[FT.first];
      for (size_t j = 0; j < F.size(); j++)
        CandE.insert(EdgeType(std::min(F[j], F[(j + 1) % F.size()]),
                              std::max(F[j], F[(j + 1) % F.size()])));
    }
    // for (auto &E : SurfE)
    for (auto &E : CandE)
      if (BadE(E)) {
        BeforeE++;
        PushEdge(E);
      }
    int NumMoves = 0, NumArcs = 0, NumStale = 0, NumEdgeMoves = 0;
    const int MaxMoves = 50 * (BeforeV + BeforeE) + 100;
    while (!Heap.empty() && (NumMoves < MaxMoves)) {
      Cand C = Heap.top();
      Heap.pop();
      std::vector<int> S = {C[1]};
      if (C[2] >= 0)
        S.push_back(C[2]);
      MoveRec R;
      int Why = 0;
      if (!PlanMove(C[3], S, C[4], FaceTask, VF, TetsOf(S), M, FaceOf, R, Why))
        continue;
      int G = Gain(R);
      if (G <= 0)
        continue;
      if (G < C[0]) {
        Heap.push({G, C[1], C[2], C[3], C[4]});
        NumStale++;
        continue;
      }
      ApplyMove(R, false, FoilOfNode, FaceTask, VF, M);
      NumMoves++;
      NumEdgeMoves += (S.size() > 1) ? 1 : 0;
      // the switch edges of the foil through S moved on the cap
      if ((DevOfTask != nullptr) && (R.K >= 1) &&
          (R.K <= (int)DevOfTask->size()) && ((*DevOfTask)[R.K - 1] != nullptr))
        MoveSwitchEdges(R, M, *(*DevOfTask)[R.K - 1], NumDevMoved,
                        NumDevLost);
      std::vector<int> CapF;
      for (auto &FD : R.Cap)
        CapF.push_back(FD.first);
      NumArcs += ConnectFoilFaces(CapF, R.K, FaceTask, M);
      std::set<int> AV;
      std::set<EdgeType> AE;
      Around(S, AV, AE);
      for (int w : AV)
        PushVertex(w);
      for (auto &E : AE)
        PushEdge(E);
    }
    // what is left, and why (the best case over the moves there)
    std::map<int, int> WhyV, WhyE;
    int LeftV = 0, LeftE = 0;
    auto BestWhy = [&](const std::vector<int> &S, const std::set<int> &Foils) {
      int Best = 9;
      std::vector<int> T = TetsOf(S);
      for (int K : Foils)
        for (int Side = 0; Side < 2; Side++) {
          MoveRec R;
          int Why = 0;
          if (PlanMove(K, S, Side, FaceTask, VF, T, M, FaceOf, R, Why))
            Why = 8; // possible, but no gain
          Best = std::min(Best, Why);
        }
      return Best;
    };
    for (auto &VFI : VF) {
      int v = VFI.first;
      if (VFI.second.empty() || !Bad(v))
        continue;
      LeftV++;
      std::map<int, std::set<int>> EdgesAtV;
      std::map<int, int> FaceAtV;
      FoilsAt(v, EdgesAtV, FaceAtV);
      std::set<int> Foils;
      for (auto &E : EdgesAtV)
        Foils.insert(E.first);
      WhyV[BestWhy({v}, Foils)]++;
    }
    // for (auto &E : SurfE)
    std::set<EdgeType> LeftCandE = SurfE;
    for (auto &FT : FaceTask) {
      const std::vector<int> &F = M.TetraInternalFaces[FT.first];
      for (size_t j = 0; j < F.size(); j++)
        LeftCandE.insert(EdgeType(std::min(F[j], F[(j + 1) % F.size()]),
                                  std::max(F[j], F[(j + 1) % F.size()])));
    }
    for (auto &E : LeftCandE)
      if (BadE(E)) {
        LeftE++;
        WhyE[BestWhy({E.first, E.second}, FoilsOnE(E))]++;
      }
    std::cout << "** Topological moves: " << NumMoves << " moves ("
              << NumEdgeMoves << " off a surface edge; " << NumArcs
              << " arcs added to the graph, " << NumStale
              << " re-ranked); problem vertices " << BeforeV << " -> " << LeftV
              // << ", shared surface edges " << BeforeE << " -> " << LeftE
              << ", shared surface / touching edges " << BeforeE << " -> "
              << LeftE
              << std::endl;
    const char *WhyName[10] = {"-",
                               "no fan",
                               "not a star of tetras",
                               "the foil ends there",
                               "no free side (another foil on it)",
                               "empty cap",
                               "cap face of a foil",
                               "the cap would cross a foil",
                               "a move exists but removes nothing",
                               "-"};
    for (auto &W : WhyV)
      std::cout << "   vertices left: " << W.second << " (best move: "
                << WhyName[W.first] << ")" << std::endl;
    for (auto &W : WhyE)
      std::cout << "   surface edges left: " << W.second << " (best move: "
                << WhyName[W.first] << ")" << std::endl;
    if ((NumDevMoved + NumDevLost) > 0)
      std::cout << "** Moves: switch lines moved on the caps " << NumDevMoved
                << ", not reconnected " << NumDevLost << " **" << std::endl;
    return NumMoves;
  }

  // SUMMARY of an untangle: the foils replaced and the contacts before /
  // after
  // ONE LINE of the result: the foils traced again / kept, the contacts,
  // the concave faces of other sets, the shared surface edges (before ->
  // after)
  static std::string SummaryLine(const Result &R) {
    char Buf[300];
    std::snprintf(Buf, sizeof(Buf),
                  "%d foils traced again, %d kept (%d passes); contacts %d "
                  "foils / %d nodes -> %d / %d; concave of other sets %d -> "
                  "%d; shared surface edges %d -> %d; touching edges %d -> "
                  "%d",
                  R.NumReplaced, R.NumKept, R.Passes, R.Before.NumFoils,
                  R.Before.NumNodes, R.After.NumFoils, R.After.NumNodes,
                  R.Before.NumConcNodes, R.After.NumConcNodes,
                  R.Before.NumSharedSurfE, R.After.NumSharedSurfE,
                  R.Before.NumTouchE, R.After.NumTouchE);
    return std::string(Buf);
  }

  static void PrintSummary(const Result &R) {
    std::cout << std::endl
              << "==================== UNTANGLE ====================" << std::endl
              << "  foils replaced " << R.NumReplaced << " in " << R.Passes
              << " passes, kept (cannot be traced) " << R.NumKept << std::endl
              << "           CONTACTS (tangent / point)                    "
                 "| CONCAVE FACES OF OTHER SETS | SURFACE EDGES"
              << std::endl
              << "           foils   nodes   contact v. on seeds    free "
                 "|  foils   nodes              | shared"
              << std::endl;
    auto Row = [](const char *Name, const Contacts &C) {
      char Buf[200];
      std::snprintf(Buf, sizeof(Buf),
                    "  %-7s %6d %7d %21d %7d | %6d %7d              | %6d",
                    Name, C.NumFoils, C.NumNodes, C.NumVertSeeds,
                    C.NumVertFree, C.NumConcFoils, C.NumConcNodes,
                    C.NumSharedSurfE);
      std::cout << Buf << std::endl;
    };
    Row("BEFORE", R.Before);
    Row("AFTER", R.After);
    std::cout << "==================================================" << std::endl
              << std::endl;
  }

  // UNTANGLE: FoilOfNode (the task of each node, 1 based, 0 none) updated
  // with the foils traced again. One foil at a time: if it uses forbidden
  // nodes it is traced again (Trace) with them off, replaced if traced.
  // Rounds until nothing changes (at most P.Passes).
  static Result Run(std::vector<int> &FoilOfNode,
                    const std::vector<std::vector<int>> &TaskChains,
                    const std::vector<std::vector<int>> &TetraInternalFaces,
                    const std::vector<FrameType> &FacesFrameField,
                    const Geo::LabelNeighOrientedGraph<ScalarType> &G,
                    const std::set<EdgeType> &ConcaveE, const Param &P,
                    TraceFn Trace, const std::set<int> *BoundaryV = nullptr,
                    const std::set<EdgeType> *SurfE = nullptr) {
    Result R;
    const int NumTasks = (int)TaskChains.size();
    // (a copy: the trace may change the graph given, e.g. the same graph
    // modified for each trace)
    const Geo::LabelNeighOrientedGraph<ScalarType> G0 = G;
    // the faces of each vertex (for the bands)
    std::map<int, std::vector<int>> VertFaces;
    for (size_t f = 0; f < TetraInternalFaces.size(); f++)
      for (int v : TetraInternalFaces[f])
        VertFaces[v].push_back((int)f);
    // (the concave nodes: no more used, the kept ones from the chains)
    // std::set<int> ConcaveNodes(G0.NodesOnConcaveE.begin(),
    //                            G0.NodesOnConcaveE.end());
    // the contacts before (counted with both rules, whatever is selected)
    Param CP = P;
    CP.ForceManifold = true;
    CP.ReserveConcave = true;
    R.Before = CountContacts(FoilOfNode, TaskChains, TetraInternalFaces,
                             FacesFrameField, G0, ConcaveE, CP);
    // the nodes of foil Id that are forbidden to it
    auto NumBad = [&](int Id, std::set<int> &Off) {
      Off.clear();
      ForbiddenNodes(Id, FoilOfNode, TaskChains, TetraInternalFaces,
                     FacesFrameField, G0, ConcaveE, P, Off, BoundaryV, SurfE);
      int Num = 0;
      for (int n : Off)
        if ((n >= 0) && (n < (int)FoilOfNode.size()) && (FoilOfNode[n] == Id))
          Num++;
      return Num;
    };
    for (int Pass = 0; Pass < P.Passes; Pass++) {
      R.Passes = Pass + 1;
      int Bad = 0, Changed = 0, Kept = 0;
      for (int Id = 1; Id <= NumTasks; Id++) {
        std::set<int> Off;
        int NB = NumBad(Id, Off);
        // (test: no constraint at all, every foil traced again in its band)
        if ((NB == 0) && !(P.TraceAll && (Pass == 0)))
          continue;
        // (only the foils on a shared surface edge: the cases left by the
        // geometric moves)
        if (P.OnlySharedSurfE && (SurfE != nullptr)) {
          std::set<EdgeType> Shared;
          SharedSurfaceEdges(FoilOfNode, TetraInternalFaces, *SurfE, ConcaveE,
                             Shared);
          bool On = false;
          for (size_t n = 0; (n < FoilOfNode.size()) && !On; n++) {
            if (FoilOfNode[n] != Id)
              continue;
            const std::vector<int> &F =
                TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode((int)n)];
            for (size_t j = 0; (j < F.size()) && !On; j++) {
              int a = F[j], b = F[(j + 1) % F.size()];
              On = (Shared.count(EdgeType(std::min(a, b), std::max(a, b))) > 0);
            }
          }
          if (!On)
            continue;
        }
        Bad++;
        std::cout << "*** Untangle, pass " << Pass + 1 << ": foil " << Id
                  << " has " << NB << " forbidden nodes, traced again"
                  << std::endl;
        // moved around: the band of the old foil, its concave nodes kept
        std::vector<bool> Region;
        // BUBBLE: free only around its contact vertices, the rest of the old
        // foil fixed (hard)
        std::set<int> BubbleF;
        if (P.Bubble) {
          std::vector<std::set<int>> FoilV;
          FoilVertices(FoilOfNode, NumTasks, TetraInternalFaces, FoilV);
          std::set<int> CV;
          ContactVertsOf(Id, Off, FoilOfNode, FoilV, TetraInternalFaces, CV);
          // FacesAroundVerts(CV, TetraInternalFaces, VertFaces, P.Rings,
          //                  BubbleF);
          // the bubble around ALL the faces of the foil that must change:
          // its forbidden nodes (contacts, concave faces of other sets) and
          // its nodes disabled in the graph (e.g. after the rebuild: the
          // repair, the singularities); out of it the foil is fixed, a node
          // there that cannot be used would be a hole
          std::set<int> FreeV = CV;
          int NumOffNodes = 0, NumDisabled = 0;
          for (size_t n = 0; n < FoilOfNode.size(); n++) {
            if (FoilOfNode[n] != Id)
              continue;
            const bool IsOff = (Off.count((int)n) > 0);
            const bool IsDis = !G0.IsEnabled((int)n);
            if (!IsOff && !IsDis)
              continue;
            NumOffNodes += IsOff ? 1 : 0;
            NumDisabled += IsDis ? 1 : 0;
            for (int v :
                 TetraInternalFaces[Field::FrameFieldM3Graph::ElemOfNode((int)n)])
              FreeV.insert(v);
          }
          // FacesAroundVerts(FreeV, TetraInternalFaces, VertFaces, P.Rings,
          //                  BubbleF);
          // (growing bubbles: 1 ring in the first pass, then one more ring
          // each pass for the foils not solved yet, up to P.Rings)
          const int RingsNow = std::max(1, std::min(P.Rings, Pass + 1));
          FacesAroundVerts(FreeV, TetraInternalFaces, VertFaces, RingsNow,
                           BubbleF);
          std::cout << "    bubble of " << RingsNow << " rings around "
                    << NumOffNodes
                    << " forbidden nodes and " << NumDisabled
                    << " disabled nodes of the foil" << std::endl;
          Region.assign(FoilOfNode.size(), false);
          for (int f : BubbleF)
            for (int d = 0; d < 3; d++) {
              int n = Field::FrameFieldM3Graph::NodeOfElemDir(f, d);
              if ((n >= 0) && (n < (int)Region.size()))
                Region[n] = true;
            }
          for (size_t n = 0; n < FoilOfNode.size(); n++)
            if (FoilOfNode[n] == Id)
              Region[n] = true;
          std::cout << "    bubble: " << CV.size() << " contact vertices, "
                    << BubbleF.size() << " faces" << std::endl;
        } else
          BandAround(Id, FoilOfNode, TetraInternalFaces, VertFaces, P.Rings,
                     Region);
        // std::vector<int> Keep;
        // for (size_t n = 0; n < FoilOfNode.size(); n++)
        //   if ((FoilOfNode[n] == Id) && (ConcaveNodes.count((int)n) > 0))
        //     Keep.push_back((int)n);
        // kept: only the concave nodes of its own chains and never one that
        // is off (a node both hard and off: infeasible at once)
        std::vector<int> Keep;
        int NumKeepDropped = 0;
        {
          std::set<int> Own(TaskChains[Id - 1].begin(),
                            TaskChains[Id - 1].end());
          for (size_t i = 0; i < G0.NodesOnConcaveE.size(); i++) {
            if ((i >= G0.NodesOnConcaveELabel.size()) ||
                (Own.count(G0.NodesOnConcaveELabel[i]) == 0))
              continue;
            int n = G0.NodesOnConcaveE[i];
            if ((n < 0) || (n >= (int)FoilOfNode.size()) ||
                (FoilOfNode[n] != Id))
              continue;
            // (off or disabled in the graph: hard would be infeasible)
            if ((Off.count(n) > 0) || !G0.IsEnabled(n)) {
              NumKeepDropped++;
              continue;
            }
            Keep.push_back(n);
          }
          // BUBBLE: the old foil out of the bubble fixed (hard)
          if (P.Bubble)
            for (size_t n = 0; n < FoilOfNode.size(); n++) {
              if (FoilOfNode[n] != Id)
                continue;
              if (BubbleF.count(Field::FrameFieldM3Graph::ElemOfNode((int)n)) >
                  0)
                continue;
              if ((Off.count((int)n) > 0) || !G0.IsEnabled((int)n)) {
                NumKeepDropped++;
                continue;
              }
              Keep.push_back((int)n);
            }
          std::sort(Keep.begin(), Keep.end());
          Keep.erase(std::unique(Keep.begin(), Keep.end()), Keep.end());
        }
        if (NumKeepDropped > 0)
          std::cout << "    " << NumKeepDropped
                    << " concave nodes of the old foil not kept (off)"
                    << std::endl;
        // (diagnostic) its own concave nodes (its seeds) and the nodes kept
        // that are off: a hard cover / hard node off is infeasible
        {
          std::set<int> Own(TaskChains[Id - 1].begin(),
                            TaskChains[Id - 1].end());
          int NumOwn = 0, NumOwnOff = 0, NumKeepOff = 0, NumRegion = 0;
          for (size_t i = 0; i < G0.NodesOnConcaveE.size(); i++) {
            if ((i >= G0.NodesOnConcaveELabel.size()) ||
                (Own.count(G0.NodesOnConcaveELabel[i]) == 0))
              continue;
            NumOwn++;
            if (Off.count(G0.NodesOnConcaveE[i]) > 0)
              NumOwnOff++;
          }
          for (int n : Keep)
            if (Off.count(n) > 0)
              NumKeepOff++;
          for (bool b : Region)
            NumRegion += b ? 1 : 0;
          std::cout << "    " << Off.size() << " nodes off; its concave nodes "
                    << NumOwnOff << " off of " << NumOwn << "; kept (hard) "
                    << NumKeepOff << " off of " << Keep.size() << "; band "
                    << NumRegion << " nodes" << std::endl;
        }
        std::vector<bool> Sol;
        if (Trace(Id, Off, Region, Keep, Sol)) {
          for (auto &t : FoilOfNode)
            if (t == Id)
              t = 0;
          for (size_t n = 0; (n < Sol.size()) && (n < FoilOfNode.size()); n++)
            if (Sol[n] && (FoilOfNode[n] == 0))
              FoilOfNode[n] = Id;
          Changed++;
        } else {
          Kept++;
          std::cout << "*** Untangle: foil " << Id
                    << " cannot be traced with the constraints, kept"
                    << std::endl;
        }
      }
      R.NumReplaced += Changed;
      R.NumKept = Kept;
      std::cout << "*** Untangle, pass " << Pass + 1 << ": " << Bad
                << " foils with forbidden nodes, " << Changed << " replaced, "
                << Kept << " kept" << std::endl;
      if ((Changed == 0) || P.TraceAll)
        break;
    }
    for (int Id = 1; Id <= NumTasks; Id++) {
      std::set<int> Off;
      if (NumBad(Id, Off) > 0)
        R.NumStillBad++;
    }
    // the contacts after
    R.After = CountContacts(FoilOfNode, TaskChains, TetraInternalFaces,
                            FacesFrameField, G0, ConcaveE, CP);
    // (the summary: PrintSummary, called by the caller at the very end)
    return R;
  }
};

#endif
