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

#ifndef FOIL_PIECES_H
#define FOIL_PIECES_H

// FOIL PIECES: the foils (faces of the tet mesh) split in DISTINCT MESHES,
// cut along the concave edges and along the regular crossings (edges where
// foils of different M3 directions meet). The pieces share their vertices
// along the cuts (one vertex list for all: they stay attached there), so
// they can be given to TetGen as internal constraints together with the
// surface, to build the tet mesh again from scratch constrained to them.
// The tangent meetings (edges with foils of the same direction, of
// different foils: not allowed) are cut too and reported.
// Output: an OBJ (one group per piece, the surface as its own group) and
// an .smesh (surface marker 1, piece i marker 1000 + i).

#include "tetgen_interface.h"
#include <algorithm>
#include <array>
#include <field_graph/graph_frame_field.h>
#include <fstream>
#include <frame_field.h>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

template <class ScalarType> class FoilPieces {
public:
  typedef Geo::Point3<ScalarType> CoordType;
  typedef Field::FrameField<ScalarType> FrameType;
  typedef std::pair<int, int> EdgeType;

  static int SurfaceMarker() { return 1; }
  static int PieceMarker(const int i) { return 1000 + i; }

  struct Result {
    // the pieces: faces (vertex triples of the tet mesh) and their foil
    std::vector<std::vector<std::array<int, 3>>> Pieces;
    std::vector<int> PieceFoil;
    // the surface of the tet mesh (faces of one tetra)
    std::vector<std::array<int, 3>> Surface;
    // the cuts
    int NumConcaveCuts = 0;
    int NumCrossingCuts = 0;
    int NumTangentEdges = 0;  // same direction, different foils
    int NumNonManifold = 0;   // more than two faces of the same foil
  };

  // the PIECES. FoilOfNode: the foil of each M3 node (0 none);
  // ConcaveE: the concave edges of the tet mesh; Tetra: the tet mesh
  static void Build(const std::vector<std::vector<int>> &TetraInternalFaces,
                    const std::vector<FrameType> &FacesFrameField,
                    const std::vector<int> &FoilOfNode,
                    const std::set<EdgeType> &ConcaveE,
                    const std::vector<std::vector<int>> &Tetra, Result &R) {
    R = Result();
    // the foil faces: face -> (foil, direction)
    std::map<int, std::pair<int, int>> FaceFoil;
    for (size_t n = 0; n < FoilOfNode.size(); n++) {
      if (FoilOfNode[n] <= 0)
        continue;
      int f = Field::FrameFieldM3Graph::ElemOfNode((int)n);
      for (int d = 0; d < 3; d++)
        if (Field::FrameFieldM3Graph::NodeOfElemDir(f, d) == (int)n)
          FaceFoil[f] = std::make_pair(FoilOfNode[n], d);
    }
    auto Edge = [](int a, int b) {
      return EdgeType(std::min(a, b), std::max(a, b));
    };
    std::map<EdgeType, std::vector<int>> EdgeFaces;
    for (auto &FF : FaceFoil) {
      const std::vector<int> &F = TetraInternalFaces[FF.first];
      for (size_t j = 0; j < F.size(); j++)
        EdgeFaces[Edge(F[j], F[(j + 1) % F.size()])].push_back(FF.first);
    }
    // the CUTS: concave edges, edges with faces of more foils (crossings:
    // different directions; tangent: the same direction), edges with more
    // than two faces of a foil
    std::set<EdgeType> Cut;
    for (auto &EF : EdgeFaces) {
      const EdgeType &E = EF.first;
      const std::vector<int> &Fs = EF.second;
      if (ConcaveE.count(E) > 0) {
        Cut.insert(E);
        R.NumConcaveCuts++;
        continue;
      }
      std::set<int> Foils;
      for (int f : Fs)
        Foils.insert(FaceFoil[f].first);
      if (Foils.size() > 1) {
        Cut.insert(E);
        // the same direction (frame transport) for two faces of different
        // foils: tangent
        bool Tangent = false;
        for (size_t i = 0; i < Fs.size() && !Tangent; i++)
          for (size_t j = i + 1; j < Fs.size() && !Tangent; j++) {
            if (FaceFoil[Fs[i]].first == FaceFoil[Fs[j]].first)
              continue;
            int dj = FacesFrameField[Fs[i]].FollowDirection(
                         FacesFrameField[Fs[j]], FaceFoil[Fs[j]].second) %
                     3;
            Tangent = (dj == FaceFoil[Fs[i]].second);
          }
        if (Tangent)
          R.NumTangentEdges++;
        else
          R.NumCrossingCuts++;
        continue;
      }
      if (Fs.size() > 2) {
        Cut.insert(E);
        R.NumNonManifold++;
      }
    }
    // the pieces: the faces of a foil joined across the edges not cut
    std::vector<int> Faces;
    std::map<int, int> Idx;
    for (auto &FF : FaceFoil) {
      Idx[FF.first] = (int)Faces.size();
      Faces.push_back(FF.first);
    }
    std::vector<int> Par(Faces.size());
    for (size_t i = 0; i < Par.size(); i++)
      Par[i] = (int)i;
    std::function<int(int)> Find = [&](int x) {
      while (Par[x] != x)
        x = Par[x] = Par[Par[x]];
      return x;
    };
    for (auto &EF : EdgeFaces) {
      if (Cut.count(EF.first) > 0)
        continue;
      for (size_t i = 1; i < EF.second.size(); i++)
        Par[Find(Idx[EF.second[0]])] = Find(Idx[EF.second[i]]);
    }
    std::map<int, int> PieceOf;
    for (size_t i = 0; i < Faces.size(); i++) {
      int r = Find((int)i);
      if (PieceOf.count(r) == 0) {
        PieceOf[r] = (int)R.Pieces.size();
        R.Pieces.push_back(std::vector<std::array<int, 3>>());
        R.PieceFoil.push_back(FaceFoil[Faces[i]].first);
      }
      const std::vector<int> &F = TetraInternalFaces[Faces[i]];
      R.Pieces[PieceOf[r]].push_back({F[0], F[1], F[2]});
    }
    // the surface of the tet mesh
    std::map<std::array<int, 3>, std::pair<int, std::array<int, 3>>> Count;
    for (auto &T : Tetra)
      for (int f = 0; f < 4; f++) {
        std::array<int, 3> K, O;
        int j = 0;
        for (int i = 0; i < 4; i++)
          if (i != f)
            O[j++] = T[i];
        K = O;
        std::sort(K.begin(), K.end());
        auto &C = Count[K];
        C.first++;
        C.second = O;
      }
    for (auto &C : Count)
      if (C.second.first == 1)
        R.Surface.push_back(C.second.second);
    std::cout << "** Foil pieces: " << R.Pieces.size() << " pieces of "
              << FaceFoil.size() << " foil faces; cuts: "
              << R.NumConcaveCuts << " concave edges, " << R.NumCrossingCuts
              << " regular crossings, " << R.NumTangentEdges
              << " TANGENT edges (not allowed), " << R.NumNonManifold
              << " non manifold edges; surface " << R.Surface.size()
              << " faces" << std::endl;
  }

  // SAVE: Base_foil_pieces.obj (groups: surface, piece_i) and
  // Base_foil_pieces.smesh (the PLC for TetGen), the used vertices only
  static bool Save(const std::string &Base, const Result &R,
                   const std::vector<CoordType> &VertPos) {
    std::map<int, int> Map;
    std::vector<CoordType> V;
    auto Id = [&](int v) {
      auto It = Map.find(v);
      if (It != Map.end())
        return It->second;
      int i = (int)V.size();
      V.push_back(VertPos[v]);
      Map[v] = i;
      return i;
    };
    std::vector<std::vector<int>> F;
    std::vector<int> M;
    std::vector<int> Group;
    for (auto &T : R.Surface) {
      F.push_back({Id(T[0]), Id(T[1]), Id(T[2])});
      M.push_back(SurfaceMarker());
      Group.push_back(-1);
    }
    for (size_t p = 0; p < R.Pieces.size(); p++)
      for (auto &T : R.Pieces[p]) {
        F.push_back({Id(T[0]), Id(T[1]), Id(T[2])});
        M.push_back(PieceMarker((int)p));
        Group.push_back((int)p);
      }
    // OBJ
    std::ofstream Out(Base + "_foil_pieces.obj");
    if (!Out.is_open())
      return false;
    Out.precision(17);
    for (auto &p : V)
      Out << "v " << p.X << " " << p.Y << " " << p.Z << "\n";
    int Curr = -2;
    for (size_t i = 0; i < F.size(); i++) {
      if (Group[i] != Curr) {
        Curr = Group[i];
        if (Curr < 0)
          Out << "g surface\n";
        else
          Out << "g piece_" << Curr << "_foil_" << R.PieceFoil[Curr] << "\n";
      }
      Out << "f " << F[i][0] + 1 << " " << F[i][1] + 1 << " " << F[i][2] + 1
          << "\n";
    }
    Out.close();
    // the PLC for TetGen
    bool Ok = Geo::TetGenInterface<ScalarType>::SaveSMesh(
        Base + "_foil_pieces.smesh", V, F, M);
    std::cout << "Saved " << Base << "_foil_pieces.obj and " << Base
              << "_foil_pieces.smesh (" << V.size() << " vertices, "
              << F.size() << " faces)" << std::endl;
    return Ok;
  }
};

#endif
