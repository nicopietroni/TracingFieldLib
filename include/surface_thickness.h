#ifndef SURFACE_THICKNESS_H
#define SURFACE_THICKNESS_H

// THICKNESS OF A CLOSED SURFACE at its vertices (shape diameter: rays in a
// cone around the inward normal, the first hit on the opposite wall, the
// median of the depths along the normal) and the SIZE FIELD it gives: at least Layers
// elements across each wall, never more than MaxSize, graded (the size
// grows at most Grading times the distance). For the adaptive remesh
// (TriRemParam::VertSize) and the sizing of TetGen (-m).

#include "Space_Query/triangle_grid_3D.h"
#include "smooth_mesh.h"
#include <point3.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <queue>
#include <utility>
#include <vector>

namespace Geo {

template <class ScalarType> class SurfaceThickness {
  typedef Geo::Point3<ScalarType> CoordType;

public:
  // THICKNESS per vertex: NumRays rays (the inward normal and NumRays - 1
  // around it at ConeDeg degrees), the first face hit that faces the ray
  // (the opposite wall seen from inside: its outward normal along the ray);
  // the median of their depths along the inward normal. No valid hit: the diagonal of the box.
  static void VertThickness(const std::vector<CoordType> &V,
                            const std::vector<std::vector<int>> &F,
                            std::vector<ScalarType> &Thick,
                            const int NumRays = 9,
                            const ScalarType ConeDeg = 30) {
    std::vector<CoordType> FN, VN;
    ComputeNormals(V, F, FN, VN);
    std::vector<std::vector<int>> VF(V.size());
    for (size_t f = 0; f < F.size(); f++)
      for (int v : F[f])
        VF[v].push_back((int)f);
    TriangleSpatialIndex<ScalarType> Grid;
    Grid.Init(V, F);
    const ScalarType Diag = Grid.bbox.Diag();
    const ScalarType MinT = Diag * (ScalarType)1e-9;
    const ScalarType Cone = ConeDeg * (ScalarType)M_PI / (ScalarType)180;
    Thick.assign(V.size(), Diag);
    int NumNone = 0;
    for (size_t v = 0; v < V.size(); v++) {
      CoordType N = VN[v];
      if (N.Norm() <= 0)
        continue;
      N.Normalize();
      CoordType In = N * (ScalarType)-1;
      // a basis around the inward direction
      CoordType A = (std::fabs(In.X) < (ScalarType)0.9) ? CoordType(1, 0, 0)
                                                       : CoordType(0, 1, 0);
      CoordType U = Geo::Cross(In, A);
      U.Normalize();
      CoordType W = Geo::Cross(In, U);
      std::vector<ScalarType> Hits;
      for (int r = 0; r < std::max(1, NumRays); r++) {
        CoordType D = In;
        if (r > 0) {
          ScalarType Phi = (ScalarType)2 * (ScalarType)M_PI * (ScalarType)(r - 1) /
                           (ScalarType)(NumRays - 1);
          D = In * std::cos(Cone) +
              (U * std::cos(Phi) + W * std::sin(Phi)) * std::sin(Cone);
          D.Normalize();
        }
        int HitF;
        ScalarType HitT;
        if (!Grid.GridRayFirstHit(V, F, V[v], D, MinT, Diag, HitF, HitT,
                                  &VF[v]))
          continue;
        // the opposite wall (seen from inside)
        if (Geo::Dot(D, FN[HitF]) <= 0)
          continue;
        // (the depth along the inward normal: a cone ray is longer by
        // 1 / cos across a flat wall)
        Hits.push_back(HitT * Geo::Dot(D, In));
      }
      if (Hits.empty()) {
        NumNone++;
        continue;
      }
      std::sort(Hits.begin(), Hits.end());
      Thick[v] = Hits[Hits.size() / 2];
    }
    if (NumNone > 0)
      std::cout << "Thickness: " << NumNone
                << " vertices without a hit (the diagonal)" << std::endl;
  }

  // SIZE FIELD from the thickness: min(MaxSize, Thick / Layers), then
  // SmoothSteps steps of smoothing that never make it coarser
  // (SmoothLaplacianlSignal of the library, then not more than its own
  // target: the fine regions widen smoothly), then graded along the edges
  // (the Lipschitz bound, not in the library)
  // (Size[j] <= Size[i] + Grading * |pi - pj|, from the smallest, Dijkstra)
  static void SizeFromThickness(const std::vector<CoordType> &V,
                                const std::vector<std::vector<int>> &F,
                                const std::vector<ScalarType> &Thick,
                                const ScalarType MaxSize, const int Layers,
                                const ScalarType Grading,
                                std::vector<ScalarType> &Size,
                                const int SmoothSteps = 5) {
    Size.assign(V.size(), MaxSize);
    for (size_t v = 0; (v < V.size()) && (v < Thick.size()); v++)
      Size[v] = std::min(MaxSize, Thick[v] / (ScalarType)std::max(1, Layers));
    // the edges
    std::vector<std::vector<int>> VV(V.size());
    for (auto &Fc : F)
      for (size_t k = 0; k < Fc.size(); k++) {
        int a = Fc[k], b = Fc[(k + 1) % Fc.size()];
        VV[a].push_back(b);
        VV[b].push_back(a);
      }
    // smoothing (the Laplacian of the signal of the library, one step at a
    // time), never coarser than the target
    const std::vector<ScalarType> Target = Size;
    // for (int s = 0; s < SmoothSteps; s++) {
    //   std::vector<ScalarType> Prev = Size;
    //   for (size_t v = 0; v < V.size(); v++) {
    //     if (VV[v].empty())
    //       continue;
    //     ScalarType Sum = Prev[v];
    //     for (int w : VV[v])
    //       Sum += Prev[w];
    //     Size[v] = std::min(Target[v], Sum / (ScalarType)(VV[v].size() + 1));
    //   }
    // }
    for (int s = 0; s < SmoothSteps; s++) {
      Geo::SmoothLaplacianlSignal<ScalarType>(V, F, Size, 1);
      for (size_t v = 0; v < Size.size(); v++)
        Size[v] = std::min(Target[v], Size[v]);
    }
    typedef std::pair<ScalarType, int> QEntry;
    std::priority_queue<QEntry, std::vector<QEntry>, std::greater<QEntry>> Q;
    for (size_t v = 0; v < V.size(); v++)
      Q.push(QEntry(Size[v], (int)v));
    while (!Q.empty()) {
      QEntry E = Q.top();
      Q.pop();
      if (E.first > Size[E.second])
        continue;
      for (int w : VV[E.second]) {
        ScalarType S =
            E.first + Grading * (V[E.second] - V[w]).Norm();
        if (S < Size[w]) {
          Size[w] = S;
          Q.push(QEntry(S, w));
        }
      }
    }
    ScalarType Min = MaxSize, Avg = 0;
    for (ScalarType S : Size) {
      Min = std::min(Min, S);
      Avg += S;
    }
    if (!Size.empty())
      Avg /= (ScalarType)Size.size();
    std::cout << "Size from the thickness (" << Layers << " layers): min "
              << Min << ", avg " << Avg << ", max " << MaxSize << std::endl;
  }
};

} // namespace Geo

#endif
