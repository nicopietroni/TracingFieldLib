#ifndef FOIL_TET_DEFORM_H
#define FOIL_TET_DEFORM_H

// THE TET MESH FOLLOWING THE SMOOTHED FOILS (as rigid as possible), and the
// new tet mesh from the external surface and the foils.
//
// - SmoothSurface: the external surface of the tet mesh smoothed on itself
//   (Taubin, reprojected on the original surface), the vertices on a foil
//   at the position of the foil (the smoothing of the foils already put
//   them on the surface), the feature vertices smoothed along the feature
//   lines and reprojected on them, the corners fixed.
// - (the internal vertices by the ARAP of the library, Geo::ARAP, in
//   MeshVolumeDecomposer::DeformWithFoils: folds allowed, the new mesh
//   comes from the surface and the foils)
// - BuildPLC: the external surface (marker 1) and the foils (marker
//   FoilMarker + i) as triangles on the vertices of the tet mesh used by
//   them (for TetGen).
// - TetRotations / TransferFrames: the rotation of each tetra (average of
//   the rotations of its vertices) and the frames of a new tet mesh from
//   the deformed old one (the tetra containing the barycenter, its frame
//   rotated).

#include "tetra_refine.h"
#include "solve/linear_constraint.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <vector>

template <class ScalarType> class FoilTetDeform {
public:
  typedef Geo::Point3<ScalarType> CoordType;
  typedef std::array<ScalarType, 4> QuatType; // w, x, y, z
  typedef std::pair<int, int> EdgeType;

  static const int FoilMarker = 1000;

  struct Param {
    // steps of the smoothing of the external surface
    int SurfSteps = 20;
    // ARAP (Geo::ARAP): max iterations, convergence (fraction of the
    // diagonal), uniform weights (true) or cotangent (the default of the
    // library; can be negative on tetras)
    int ArapIter = 30;
    ScalarType ArapConverge = (ScalarType)1e-4;
    bool ArapUniform = true;
    // SOFT FOILS: the internal vertices of the foils are not fixed at the
    // smoothed foils, they are attracted (weight FoilWeight) to the tangent
    // planes of the smoothed foils (they can slide along them) and ARAP
    // decides: where following the smoothed foil would crush the tetras the
    // foil stays behind. 0: fixed at the smoothed foils (as before)
    // ScalarType FoilWeight = (ScalarType)4;
    // (relative to the ARAP row of the vertex, i.e. times its valence: high,
    // the foils follow the smoothed ones; then, round after round, the
    // weight of the foil vertices of the tetras smaller than MinVolRatio
    // times their rest volume (or inverted) is halved: the foil stays
    // behind only where the tetras would be crushed)
    // ScalarType FoilWeight = (ScalarType)10;
    // (the weight halved per vertex made bumps, and the rest shape of ARAP,
    // the original foils, pulled their bumps back: now FoilWeight is the
    // weight of the SHAPE of the smoothed foils, the Laplacian coordinates
    // on each foil, never changed: the foil keeps the smoothed shape and
    // only moves with a smooth displacement. The position (the tangent
    // planes) with the weaker FoilAttach, the one halved where the tetras
    // are crushed)
    ScalarType FoilWeight = (ScalarType)10;
    ScalarType FoilAttach = (ScalarType)1;
    ScalarType MinVolRatio = (ScalarType)0.2;
    int SoftRounds = 8;
  };

  // THE SHAPE OF THE FOILS: per foil vertex on a soft tet mesh vertex
  // (Soft[v]) its Laplacian coordinates on the foil kept, x - avg(nbrs) =
  // the same of the smoothed foils (FoilVertices), weight W[v]. Neighbours:
  // the foil ones; on a border of the foil (a hole inside the volume) the 2
  // border ones (1D, the hole does not shrink); on a curve where foils
  // cross (tet vertex in more foils) the 2 neighbours on the curve (1D,
  // once); junctions and ends: none
  static void FoilShapeConstraints(
      const size_t NumV,
      const std::vector<std::vector<CoordType>> &FoilVertices,
      const std::vector<std::vector<std::vector<int>>> &FoilFaces,
      const std::vector<std::vector<int>> &FoilVertOriginalIdx,
      const std::vector<char> &Soft, const std::vector<ScalarType> &W,
      std::vector<Geo::LinearConstraint<ScalarType>> &Constr) {
    const size_t NF = std::min(FoilVertices.size(),
                               std::min(FoilFaces.size(),
                                        FoilVertOriginalIdx.size()));
    // the number of foils on each tet vertex
    std::vector<int> NumFoils(NumV, 0);
    for (size_t i = 0; i < NF; i++) {
      std::set<int> S;
      for (int O : FoilVertOriginalIdx[i])
        if ((O >= 0) && (O < (int)NumV))
          S.insert(O);
      for (int O : S)
        NumFoils[O]++;
    }
    std::vector<char> Done(NumV, 0);
    for (size_t i = 0; i < NF; i++) {
      const std::vector<CoordType> &V = FoilVertices[i];
      const std::vector<int> &OI = FoilVertOriginalIdx[i];
      if (OI.size() < V.size())
        continue;
      // edges of the foil and the faces on them
      std::map<std::pair<int, int>, int> ECount;
      for (const std::vector<int> &F : FoilFaces[i])
        for (size_t a = 0; a < F.size(); a++) {
          int A = F[a], B = F[(a + 1) % F.size()];
          ECount[std::make_pair(std::min(A, B), std::max(A, B))]++;
        }
      std::vector<std::vector<int>> All(V.size()), Border(V.size()),
          Curve(V.size());
      for (const auto &E : ECount) {
        int A = E.first.first, B = E.first.second;
        All[A].push_back(B);
        All[B].push_back(A);
        if (E.second == 1) {
          Border[A].push_back(B);
          Border[B].push_back(A);
        }
        if ((OI[A] >= 0) && (OI[B] >= 0) && (NumFoils[OI[A]] > 1) &&
            (NumFoils[OI[B]] > 1)) {
          Curve[A].push_back(B);
          Curve[B].push_back(A);
        }
      }
      for (size_t j = 0; j < V.size(); j++) {
        int O = OI[j];
        if ((O < 0) || (O >= (int)NumV) || !Soft[O] || Done[O])
          continue;
        const std::vector<int> *Nb = &All[j];
        if (NumFoils[O] > 1)
          Nb = &Curve[j];
        else if (!Border[j].empty())
          Nb = &Border[j];
        const bool OneD = (Nb != &All[j]);
        if (OneD && (Nb->size() != 2))
          continue;
        if (Nb->empty())
          continue;
        bool Ok = true;
        for (int n : *Nb)
          Ok &= (OI[n] >= 0) && (OI[n] < (int)NumV);
        if (!Ok)
          continue;
        // (a vertex on more foils: once)
        if (NumFoils[O] > 1)
          Done[O] = 1;
        CoordType Avg(0, 0, 0);
        for (int n : *Nb)
          Avg += V[n];
        Avg /= (ScalarType)Nb->size();
        CoordType Delta = V[j] - Avg;
        for (int k = 0; k < 3; k++) {
          Geo::LinearConstraint<ScalarType> C;
          C.LHSide.push_back(Geo::VarTerm<ScalarType>(O, k, (ScalarType)1));
          for (int n : *Nb)
            C.LHSide.push_back(Geo::VarTerm<ScalarType>(
                OI[n], k, -(ScalarType)1 / (ScalarType)Nb->size()));
          C.RHSide = Delta.cV(k);
          C.Weight = W[O];
          Constr.push_back(C);
        }
      }
    }
  }

  // THE TANGENT PLANES OF THE FOILS at each tet mesh vertex: per foil
  // touching the vertex, the position of the foil vertex and the normal of
  // the foil there (area weighted average of its faces). Planes[v]: pairs
  // (point, unit normal), empty for the vertices not on a foil
  static void FoilPlanes(
      const size_t NumV,
      const std::vector<std::vector<CoordType>> &FoilVertices,
      const std::vector<std::vector<std::vector<int>>> &FoilFaces,
      const std::vector<std::vector<int>> &FoilVertOriginalIdx,
      std::vector<std::vector<std::pair<CoordType, CoordType>>> &Planes) {
    Planes.assign(NumV, std::vector<std::pair<CoordType, CoordType>>());
    for (size_t i = 0; (i < FoilVertices.size()) && (i < FoilFaces.size()) &&
                       (i < FoilVertOriginalIdx.size());
         i++) {
      const std::vector<CoordType> &V = FoilVertices[i];
      std::vector<CoordType> N(V.size(), CoordType(0, 0, 0));
      for (const std::vector<int> &F : FoilFaces[i]) {
        if (F.size() < 3)
          continue;
        // (polygon: fan from the first vertex; the cross product is twice
        // the area: area weighted)
        for (size_t k = 1; k + 1 < F.size(); k++) {
          CoordType Nf = Geo::Cross(V[F[k]] - V[F[0]], V[F[k + 1]] - V[F[0]]);
          // (consistent orientation not needed: the sign is aligned)
          for (size_t a = 0; a < F.size(); a++) {
            if (Geo::Dot(N[F[a]], Nf) < 0)
              N[F[a]] -= Nf;
            else
              N[F[a]] += Nf;
          }
        }
      }
      for (size_t j = 0; (j < V.size()) && (j < FoilVertOriginalIdx[i].size());
           j++) {
        int O = FoilVertOriginalIdx[i][j];
        if ((O < 0) || (O >= (int)NumV))
          continue;
        ScalarType L = N[j].Norm();
        if (L <= 0)
          continue;
        Planes[O].push_back(std::make_pair(V[j], N[j] / L));
      }
    }
  }

  // the position of each tet mesh vertex on a foil (average of its foil
  // vertices); OnFoil: true for them
  static void FoilPositions(
      const size_t NumV,
      const std::vector<std::vector<CoordType>> &FoilVertices,
      const std::vector<std::vector<int>> &FoilVertOriginalIdx,
      std::vector<char> &OnFoil, std::vector<CoordType> &FoilPos) {
    OnFoil.assign(NumV, 0);
    FoilPos.assign(NumV, CoordType(0, 0, 0));
    std::vector<int> Cnt(NumV, 0);
    for (size_t i = 0;
         (i < FoilVertices.size()) && (i < FoilVertOriginalIdx.size()); i++)
      for (size_t j = 0; (j < FoilVertices[i].size()) &&
                         (j < FoilVertOriginalIdx[i].size());
           j++) {
        int O = FoilVertOriginalIdx[i][j];
        if ((O < 0) || (O >= (int)NumV))
          continue;
        FoilPos[O] += FoilVertices[i][j];
        Cnt[O]++;
      }
    for (size_t v = 0; v < NumV; v++)
      if (Cnt[v] > 0) {
        OnFoil[v] = 1;
        FoilPos[v] /= (ScalarType)Cnt[v];
      }
  }

  // the vertices on the external surface of the tet mesh
  static void SurfaceVerts(const std::vector<std::vector<int>> &Tetra,
                           const size_t NumV, std::vector<char> &OnSurf,
                           std::set<std::array<int, 3>> *SurfF = nullptr) {
    std::set<std::array<int, 3>> BF;
    TetraRefine::BoundaryFaces(Tetra, BF);
    OnSurf.assign(NumV, 0);
    for (auto &F : BF)
      for (int v : F)
        OnSurf[v] = 1;
    if (SurfF != nullptr)
      SurfF->swap(BF);
  }

  // SMOOTHING OF THE EXTERNAL SURFACE of the tet mesh (Pos: in the rest
  // positions, out the smoothed ones; only the surface vertices change).
  // ReprojV / ReprojF: the original surface; FeatureE: the feature edges
  // (pairs of tet mesh vertices); CornerV: the corners (tet mesh vertices);
  // the vertices on a foil go to the position of the foil and stay there
  static void SmoothSurface(std::vector<CoordType> &Pos,
                            const std::vector<std::vector<int>> &Tetra,
                            const std::vector<char> &OnFoil,
                            const std::vector<CoordType> &FoilPos,
                            const std::vector<CoordType> &ReprojV,
                            const std::vector<std::vector<int>> &ReprojF,
                            const std::vector<EdgeType> &FeatureE,
                            const std::set<int> &CornerV, const int Steps) {
    const size_t N = Pos.size();
    std::vector<char> OnSurf;
    std::set<std::array<int, 3>> SurfF;
    SurfaceVerts(Tetra, N, OnSurf, &SurfF);
    // surface neighbours
    std::vector<std::set<int>> VV(N);
    for (auto &F : SurfF)
      for (int k = 0; k < 3; k++) {
        VV[F[k]].insert(F[(k + 1) % 3]);
        VV[F[(k + 1) % 3]].insert(F[k]);
      }
    // feature neighbours and segments (rest positions)
    std::vector<std::vector<int>> FV(N);
    std::vector<std::pair<CoordType, CoordType>> Segs;
    for (auto &E : FeatureE) {
      FV[E.first].push_back(E.second);
      FV[E.second].push_back(E.first);
      Segs.push_back(std::make_pair(Pos[E.first], Pos[E.second]));
    }
    // 0 fixed, 1 regular surface, 2 feature (1D)
    std::vector<char> Kind(N, 0);
    for (size_t v = 0; v < N; v++) {
      if (!OnSurf[v])
        continue;
      if (OnFoil[v]) {
        Pos[v] = FoilPos[v];
        continue;
      }
      if (CornerV.count((int)v) > 0)
        continue;
      if (!FV[v].empty())
        Kind[v] = (FV[v].size() == 2) ? 2 : 0;
      else
        Kind[v] = 1;
    }
    Geo::TriangleSpatialIndex<ScalarType> TriGrid;
    TriGrid.Init(ReprojV, ReprojF);
    const ScalarType Diag = TriGrid.bbox.Diag();
    // one step: towards the average of the neighbours with weight w
    auto Step = [&](const ScalarType w) {
      std::vector<CoordType> Prev = Pos;
      for (size_t v = 0; v < N; v++) {
        if (Kind[v] == 0)
          continue;
        CoordType Avg(0, 0, 0);
        int Num = 0;
        if (Kind[v] == 2) {
          for (int n : FV[v]) {
            Avg += Prev[n];
            Num++;
          }
        } else
          for (int n : VV[v]) {
            Avg += Prev[n];
            Num++;
          }
        if (Num == 0)
          continue;
        Avg /= (ScalarType)Num;
        Pos[v] = Prev[v] + (Avg - Prev[v]) * w;
      }
    };
    for (int s = 0; s < Steps; s++) {
      // Taubin (no shrinking)
      Step((ScalarType)0.5);
      Step((ScalarType)-0.53);
      // reprojection
      for (size_t v = 0; v < N; v++) {
        if (Kind[v] == 1) {
          int ClosestF;
          CoordType ClosestPos;
          TriGrid.GridClosest(ReprojV, ReprojF, Pos[v], Diag, ClosestF,
                              ClosestPos);
          Pos[v] = ClosestPos;
        } else if (Kind[v] == 2) {
          ScalarType MinD = std::numeric_limits<ScalarType>::max();
          CoordType Best = Pos[v];
          for (auto &S : Segs) {
            CoordType C = ClosestOnSegment(S.first, S.second, Pos[v]);
            ScalarType D = (C - Pos[v]).Norm();
            if (D < MinD) {
              MinD = D;
              Best = C;
            }
          }
          Pos[v] = Best;
        }
      }
    }
  }

  // the rotation of each tetra: the average of the ones of its vertices
  static void TetRotations(const std::vector<std::vector<int>> &Tetra,
                           const std::vector<QuatType> &VertRot,
                           std::vector<QuatType> &TetRot) {
    TetRot.assign(Tetra.size(), QuatType{1, 0, 0, 0});
    for (size_t t = 0; t < Tetra.size(); t++) {
      QuatType S = {0, 0, 0, 0};
      QuatType Ref = VertRot[Tetra[t][0]];
      for (int v : Tetra[t]) {
        QuatType q = VertRot[v];
        // the same hemisphere (q and -q the same rotation)
        ScalarType d = 0;
        for (int k = 0; k < 4; k++)
          d += q[k] * Ref[k];
        for (int k = 0; k < 4; k++)
          S[k] += (d < 0) ? -q[k] : q[k];
      }
      TetRot[t] = Normalize(S);
    }
  }

  // THE FRAMES OF A NEW TET MESH from the old one deformed (OldPos, folds
  // allowed): the old tetra containing the barycenter of the new one (the
  // closest barycenter if none), its frame rotated by the rotation of the
  // tetra. Returns the number of new tetras not inside an old one
  template <class FrameType>
  static int TransferFrames(const std::vector<CoordType> &OldPos,
                            const std::vector<std::vector<int>> &OldTetra,
                            const std::vector<FrameType> &OldFrames,
                            const std::vector<QuatType> &OldTetRot,
                            const std::vector<CoordType> &NewPos,
                            const std::vector<std::vector<int>> &NewTetra,
                            std::vector<FrameType> &NewFrames) {
    // the grid of the old tetras (cells: about the average size)
    CoordType Min = OldPos[0], Max = OldPos[0];
    for (auto &P : OldPos) {
      Min = CoordType(std::min(Min.X, P.X), std::min(Min.Y, P.Y),
                      std::min(Min.Z, P.Z));
      Max = CoordType(std::max(Max.X, P.X), std::max(Max.Y, P.Y),
                      std::max(Max.Z, P.Z));
    }
    ScalarType Vol = (Max.X - Min.X) * (Max.Y - Min.Y) * (Max.Z - Min.Z);
    ScalarType Cell =
        std::cbrt(std::max(Vol, (ScalarType)1e-20) /
                  (ScalarType)std::max<size_t>(OldTetra.size(), 1)) *
        2;
    auto Key = [&](const CoordType &P) {
      return std::array<int, 3>{(int)std::floor((P.X - Min.X) / Cell),
                                (int)std::floor((P.Y - Min.Y) / Cell),
                                (int)std::floor((P.Z - Min.Z) / Cell)};
    };
    std::map<std::array<int, 3>, std::vector<int>> Grid;
    std::vector<CoordType> OldBary(OldTetra.size());
    for (size_t t = 0; t < OldTetra.size(); t++) {
      CoordType TMin = OldPos[OldTetra[t][0]], TMax = TMin;
      CoordType B(0, 0, 0);
      for (int v : OldTetra[t]) {
        const CoordType &P = OldPos[v];
        B += P;
        TMin = CoordType(std::min(TMin.X, P.X), std::min(TMin.Y, P.Y),
                         std::min(TMin.Z, P.Z));
        TMax = CoordType(std::max(TMax.X, P.X), std::max(TMax.Y, P.Y),
                         std::max(TMax.Z, P.Z));
      }
      OldBary[t] = B / (ScalarType)4;
      std::array<int, 3> K0 = Key(TMin), K1 = Key(TMax);
      for (int x = K0[0]; x <= K1[0]; x++)
        for (int y = K0[1]; y <= K1[1]; y++)
          for (int z = K0[2]; z <= K1[2]; z++)
            Grid[{x, y, z}].push_back((int)t);
    }
    NewFrames.resize(NewTetra.size());
    int NumOut = 0;
    for (size_t t = 0; t < NewTetra.size(); t++) {
      CoordType B(0, 0, 0);
      for (int v : NewTetra[t])
        B += NewPos[v];
      B /= (ScalarType)4;
      int Found = -1;
      std::array<int, 3> K = Key(B);
      auto It = Grid.find(K);
      if (It != Grid.end())
        for (int o : It->second)
          if (Inside(OldPos, OldTetra[o], B)) {
            Found = o;
            break;
          }
      if (Found < 0) {
        NumOut++;
        // the closest barycenter, rings of cells around
        ScalarType MinD = std::numeric_limits<ScalarType>::max();
        for (int r = 1; (r < 64) && (Found < 0); r++) {
          for (int x = K[0] - r; x <= K[0] + r; x++)
            for (int y = K[1] - r; y <= K[1] + r; y++)
              for (int z = K[2] - r; z <= K[2] + r; z++) {
                auto I = Grid.find({x, y, z});
                if (I == Grid.end())
                  continue;
                for (int o : I->second) {
                  ScalarType D = (OldBary[o] - B).Norm();
                  if (D < MinD) {
                    MinD = D;
                    Found = o;
                  }
                }
              }
        }
        if (Found < 0)
          for (size_t o = 0; o < OldTetra.size(); o++) {
            ScalarType D = (OldBary[o] - B).Norm();
            if (D < MinD) {
              MinD = D;
              Found = (int)o;
            }
          }
      }
      FrameType F = OldFrames[Found];
      std::array<ScalarType, 9> R = QuatToMatrix(OldTetRot[Found]);
      for (int d = 0; d < 3; d++)
        F.D[d] = Apply(R, F.D[d]);
      F.Pos = B;
      NewFrames[t] = F;
    }
    return NumOut;
  }

  // THE PLC: the external surface of the tet mesh (marker 1) and the faces
  // of the foils (FoilMarker + i, the first foil when a face is in more
  // foils) on the vertices of the tet mesh used by them (positions Pos).
  // PlcToTet: the tet mesh vertex of each PLC vertex
  static void BuildPLC(const std::vector<CoordType> &Pos,
                       const std::vector<std::vector<int>> &Tetra,
                       const std::vector<std::vector<std::vector<int>>> &FoilFaces,
                       const std::vector<std::vector<int>> &FoilVertOriginalIdx,
                       std::vector<CoordType> &PV,
                       std::vector<std::vector<int>> &PF, std::vector<int> &PM,
                       std::vector<int> &PlcToTet) {
    PV.clear();
    PF.clear();
    PM.clear();
    PlcToTet.clear();
    std::map<int, int> TetToPlc;
    auto Idx = [&](int v) {
      auto It = TetToPlc.find(v);
      if (It != TetToPlc.end())
        return It->second;
      int i = (int)PV.size();
      TetToPlc[v] = i;
      PV.push_back(Pos[v]);
      PlcToTet.push_back(v);
      return i;
    };
    std::set<std::array<int, 3>> Done;
    std::set<std::array<int, 3>> BF;
    TetraRefine::BoundaryFaces(Tetra, BF);
    // the surface oriented as in the tetras (outwards)
    for (auto &T : Tetra)
      for (int k = 0; k < 4; k++) {
        std::array<int, 3> F = {T[(k + 1) % 4], T[(k + 2) % 4],
                                T[(k + 3) % 4]};
        std::array<int, 3> S = F;
        std::sort(S.begin(), S.end());
        if ((BF.count(S) == 0) || !Done.insert(S).second)
          continue;
        PF.push_back({Idx(F[0]), Idx(F[1]), Idx(F[2])});
        PM.push_back(1);
      }
    int NumDup = 0;
    for (size_t i = 0;
         (i < FoilFaces.size()) && (i < FoilVertOriginalIdx.size()); i++)
      for (auto &F : FoilFaces[i]) {
        if (F.size() != 3)
          continue;
        std::array<int, 3> T;
        bool Ok = true;
        for (int k = 0; k < 3; k++) {
          if ((F[k] < 0) || (F[k] >= (int)FoilVertOriginalIdx[i].size())) {
            Ok = false;
            break;
          }
          T[k] = FoilVertOriginalIdx[i][F[k]];
          Ok &= (T[k] >= 0) && (T[k] < (int)Pos.size());
        }
        if (!Ok)
          continue;
        std::array<int, 3> S = T;
        std::sort(S.begin(), S.end());
        if ((S[0] == S[1]) || (S[1] == S[2]))
          continue;
        if (!Done.insert(S).second) {
          NumDup++;
          continue;
        }
        PF.push_back({Idx(T[0]), Idx(T[1]), Idx(T[2])});
        PM.push_back(FoilMarker + (int)i);
      }
    std::cout << "PLC: " << PV.size() << " vertices, " << PF.size()
              << " triangles (" << NumDup
              << " foil faces in more foils or on the surface)" << std::endl;
  }

  // THE FOILS ON THE NEW MESH from the triangles of TetGen on the input
  // facets (OutF, OutFM: marker FoilMarker + i): per foil its vertices
  // (local), faces, and the tet mesh vertex of each (as the main has them)
  static void FoilsFromMarkers(
      const std::vector<CoordType> &V, const std::vector<std::vector<int>> &OutF,
      const std::vector<int> &OutFM, const size_t NumFoils,
      std::vector<std::vector<CoordType>> &FoilVertices,
      std::vector<std::vector<std::vector<int>>> &FoilFaces,
      std::vector<std::vector<int>> &FoilVertOriginalIdx) {
    FoilVertices.assign(NumFoils, std::vector<CoordType>());
    FoilFaces.assign(NumFoils, std::vector<std::vector<int>>());
    FoilVertOriginalIdx.assign(NumFoils, std::vector<int>());
    std::vector<std::map<int, int>> Local(NumFoils);
    for (size_t f = 0; (f < OutF.size()) && (f < OutFM.size()); f++) {
      int i = OutFM[f] - FoilMarker;
      if ((i < 0) || (i >= (int)NumFoils))
        continue;
      std::vector<int> F;
      for (int v : OutF[f]) {
        auto It = Local[i].find(v);
        if (It == Local[i].end()) {
          It = Local[i].insert(std::make_pair(v, (int)FoilVertices[i].size()))
                   .first;
          FoilVertices[i].push_back(V[v]);
          FoilVertOriginalIdx[i].push_back(v);
        }
        F.push_back(It->second);
      }
      FoilFaces[i].push_back(F);
    }
  }

  // ------------------------------------------------------------------------
  // small geometry
  // ------------------------------------------------------------------------

  static CoordType ClosestOnSegment(const CoordType &A, const CoordType &B,
                                    const CoordType &P) {
    CoordType D = B - A;
    ScalarType L2 = D.X * D.X + D.Y * D.Y + D.Z * D.Z;
    if (L2 <= 0)
      return A;
    CoordType AP = P - A;
    ScalarType t = (AP.X * D.X + AP.Y * D.Y + AP.Z * D.Z) / L2;
    t = std::max((ScalarType)0, std::min((ScalarType)1, t));
    return A + D * t;
  }

  static ScalarType Det(const CoordType &A, const CoordType &B,
                        const CoordType &C, const CoordType &D) {
    CoordType U = B - A, V = C - A, W = D - A;
    return U.X * (V.Y * W.Z - V.Z * W.Y) - U.Y * (V.X * W.Z - V.Z * W.X) +
           U.Z * (V.X * W.Y - V.Y * W.X);
  }

  // P inside the tetra (any orientation: folded tetras too)
  static bool Inside(const std::vector<CoordType> &Pos, const std::vector<int> &T,
                     const CoordType &P) {
    const CoordType &A = Pos[T[0]], &B = Pos[T[1]], &C = Pos[T[2]],
                    &D = Pos[T[3]];
    ScalarType V = Det(A, B, C, D);
    if (V == 0)
      return false;
    ScalarType S[4] = {Det(P, B, C, D), Det(A, P, C, D), Det(A, B, P, D),
                       Det(A, B, C, P)};
    for (int k = 0; k < 4; k++)
      if (S[k] * V < 0)
        return false;
    return true;
  }

  static QuatType Normalize(QuatType q) {
    ScalarType n = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    if (n <= 0)
      return QuatType{1, 0, 0, 0};
    for (int k = 0; k < 4; k++)
      q[k] /= n;
    return q;
  }

  static std::array<ScalarType, 9> QuatToMatrix(const QuatType &q) {
    const ScalarType w = q[0], x = q[1], y = q[2], z = q[3];
    return {1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y),
            2 * (x * y + w * z),     1 - 2 * (x * x + z * z), 2 * (y * z - w * x),
            2 * (x * z - w * y),     2 * (y * z + w * x), 1 - 2 * (x * x + y * y)};
  }

  static CoordType Apply(const std::array<ScalarType, 9> &R, const CoordType &P) {
    return CoordType(R[0] * P.X + R[1] * P.Y + R[2] * P.Z,
                     R[3] * P.X + R[4] * P.Y + R[5] * P.Z,
                     R[6] * P.X + R[7] * P.Y + R[8] * P.Z);
  }

};

#endif
