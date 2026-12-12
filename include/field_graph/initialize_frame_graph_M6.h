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

#ifndef INITIALIZE_M6_GRAPH
#define INITIALIZE_M6_GRAPH

#include "../cross_field.h"
#include "../frame_field.h"
#include "../point3.h"
#include "best_rotation.h"
#include "connectivity.h"
#include "graph.h"
#include "graph_cross_field.h"
#include "graph_frame_field.h"
#include "label_graph.h"
#include "mesh_functions.h"
#include "mesh_mapping.h"
#include "patch_basic.h"
#include "polyhedra_mesh_functions.h"

#include <algorithm>
#include <set>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <map>
#include <ostream>
#include <random>
#include <stdio.h>
#include <utility>
#include <vector>

namespace Geo {

template <class ScalarType> class M6LabelGraphInitialize {

  static bool CanConnectM6(const std::vector<Geo::Point3<ScalarType>> &VertPos,
                           const std::vector<int> &Face0,
                           const std::vector<int> &Face1,
                           const Geo::Point3<ScalarType> &FrameDir,
                           const ScalarType &MaxDrift, ScalarType &Weight) {
    ScalarType MinWVal = 0.000001;

    Geo::Point3<ScalarType> Bary0(0, 0, 0);
    Geo::Point3<ScalarType> Bary1(0, 0, 0);
    for (size_t i = 0; i < 3; i++)
      Bary0 += VertPos[Face0[i]];
    for (size_t i = 0; i < 3; i++)
      Bary1 += VertPos[Face1[i]];

    Bary0 /= 3;
    Bary1 /= 3;
    Geo::Point3<ScalarType> DirTest = (Bary1 - Bary0);
    DirTest.Normalize();
    ScalarType Angle = fabs(Geo::AngleDeg(DirTest, FrameDir));

    if (Angle > MaxDrift)
      return false;

    // Weight = MinWVal + pow(Angle / MaxDrift, 2);
    // (a step along the direction cost almost nothing whatever its length:
    // the distances of the Dijkstra were not lengths, a far node reached
    // by aligned steps was "closer" than a near one). The LENGTH of the
    // step, weighted by its drift from the direction of the field
    ScalarType Len = (Bary1 - Bary0).Norm();
    Weight = MinWVal + Len * ((ScalarType)1 + pow(Angle / MaxDrift, 2));

    if (Angle > MaxDrift)
      Weight += 1;

    return true;
  }

  static bool IsDeadEnd(LabelNeighOrientedGraph<ScalarType> &Facegraph,
                        int IndexN) {
    assert(IndexN >= 0);
    assert(IndexN < Facegraph.NumNodes());
    if (!Facegraph.IsEnabled(IndexN))
      return true;

    for (size_t e = 0; e < 3; e++) {

      if (Facegraph.IsExitLabel(IndexN, e))
        continue;

      std::vector<int> IndexNeigh;
      std::vector<ScalarType> WeightNeigh;
      Facegraph.ActiveNeigh(IndexN, e, IndexNeigh, WeightNeigh);

      if (IndexNeigh.size() == 0)
        return true;
    }
    return false;
  }

  static void InitAlignW(
      Geo::LabelNeighOrientedGraph<ScalarType> &Facegraph,
      const std::vector<Geo::Point3<ScalarType>> &VertPos,
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::vector<Field::FrameField<ScalarType>> &FacesFrameField) {
    Facegraph.NodeW.clear();
    Facegraph.NodeW.resize(Facegraph.NumNodes(), 0);

    std::vector<Point3<ScalarType>> FaceNormals;
    ComputeFaceNormals(VertPos, TetraInternalFaces, FaceNormals);
    // for (size_t i = 0; i < Facegraph.NumNodes(); i++) {
    //   int IndexF = Field::FrameFieldM3Graph::ElemOfNode(i);
    //   int IndexD = Field::FrameFieldM3Graph::DirOfNode(i);
    //   ...
    //   Facegraph.NodeW[i] = Geo::AngleDeg(NormF, testDir) / (ScalarType)90;
    // }
    // (the M6 indexing: six nodes for each face, the oriented direction of
    // the node; before the M3 indexing, out of the faces. The streamlines
    // go along the faces: 0 for a direction in the plane of the face, 1
    // along its normal; a degenerate face 1)
    for (size_t f = 0; f < TetraInternalFaces.size(); f++) {
      Geo::Point3<ScalarType> NormF = FaceNormals[f];
      for (int d = 0; d < 6; d++) {
        int IndexN = Field::FrameFieldGraph::NodeOfPolyFrame((int)f, d);
        if ((IndexN < 0) || (IndexN >= (int)Facegraph.NumNodes()))
          continue;
        Geo::Point3<ScalarType> testDir = FacesFrameField[f].GetDirection(d);
        ScalarType Ang = Geo::AngleDeg(NormF, testDir);
        if (Ang > (ScalarType)90)
          Ang = (ScalarType)180 - Ang;
        ScalarType W = (ScalarType)1 - Ang / (ScalarType)90;
        if (!(W >= 0) || !(W <= 1))
          W = 1;
        Facegraph.NodeW[IndexN] = W;
      }
    }
  }

public:
  static void InitM6(
      Geo::LabelNeighOrientedGraph<ScalarType> &Facegraph,
      const std::vector<Geo::Point3<ScalarType>> &VertPos,
      const std::vector<std::vector<int>> &TetraInternalFaces,
      const std::vector<Geo::Point3<ScalarType>> &SurfVertPos,
      const std::vector<std::vector<int>> &SurfFaces,
      // const std::vector<std::pair<int,int> > &SurfConvexE,
      // const std::vector<std::pair<int,int> > &SurfConcaveE,
      const std::vector<Field::FrameField<ScalarType>> &FacesFrameField,
      const ScalarType &MaxDrift = 120,
      // the concave features (edges of the surface, surface vertex indices):
      // at their vertices the tangent directions and the exits from the
      // normals of the incident surface FACES, not from the vertex normal
      // (null: as before)
      const std::vector<std::pair<int, int>> *SurfConcaveE = nullptr,
      // the faces linked to a face: the ones sharing an edge with it (1),
      // or also their neighbours (2), and so on (more directions: the step
      // from a face to a farther one can follow the field better)
      const int JumpRings = 1) {

    // create one instance for each direction
    Facegraph.AllocateNodes(TetraInternalFaces.size() * 6, 3);

    std::vector<int> FaceMap;
    int MappedFNum = Geo::FindFacesCorrespondences(
        VertPos, TetraInternalFaces, SurfVertPos, SurfFaces, FaceMap);
    assert(MappedFNum == SurfFaces.size());

    std::vector<int> VerteMap;
    int MappedVNum = FindVertCorrespondences(VertPos, SurfVertPos, VerteMap);
    assert(MappedVNum == SurfVertPos.size());

    // set all nodes of external faces as tangent
    for (size_t i = 0; i < FaceMap.size(); i++) {
      if (FaceMap[i] == -1)
        continue;
      std::vector<int> IndexN;
      Field::FrameFieldGraph::NodesOfPoly(i, IndexN);

      // set the one on surfaces as tangent
      for (size_t j = 0; j < IndexN.size(); j++) {
        assert(IndexN[j] >= 0);
        assert(IndexN[j] < Facegraph.NumNodes());
        Facegraph.NodeType(IndexN[j]) = TangentDomain;
      }
    }

    // then save the external edges
    std::set<std::pair<int, int>> ExtEdges;
    for (size_t i = 0; i < FaceMap.size(); i++) {
      if (FaceMap[i] == -1)
        continue;
      // then set directions for edges
      int sizeF = TetraInternalFaces[i].size();
      assert(sizeF == 3);
      for (size_t j = 0; j < sizeF; j++) {
        int IndexV0 = TetraInternalFaces[i][j];
        int IndexV1 = TetraInternalFaces[i][(j + 1) % sizeF];
        std::pair<int, int> KeyE(std::min(IndexV0, IndexV1),
                                 std::max(IndexV0, IndexV1));
        ExtEdges.insert(KeyE);
      }
    }

    std::vector<Geo::Point3<ScalarType>> FaceNormals, VertNorm;
    ComputeNormals<ScalarType>(SurfVertPos, SurfFaces, FaceNormals, VertNorm);
    // the orientation of the surface (signed volume): +1 if the face normals
    // point outside
    ScalarType OutSign = 1;
    {
      ScalarType Vol = 0;
      for (size_t f = 0; f < SurfFaces.size(); f++)
        for (size_t j = 1; j + 1 < SurfFaces[f].size(); j++)
          Vol += Geo::Dot(SurfVertPos[SurfFaces[f][0]],
                          Geo::Cross(SurfVertPos[SurfFaces[f][j]],
                                     SurfVertPos[SurfFaces[f][j + 1]]));
      if (Vol < 0)
        OutSign = -1;
    }

    // CONCAVE VERTICES (surface indices) and the surface faces around each
    // surface vertex. At a vertex of a concave edge the vertex normal is
    // the bisector of the two sides: its closest direction of the frame is
    // one of the two normals by chance, and its four orthogonal ones (set
    // tangent) took one of the two directions going INTO the volume. There
    // the field is aligned to the normals of the faces: the tangent
    // directions are the ones orthogonal to the closest directions of ALL
    // the normals of the incident faces (on an edge: the two along it)
    std::set<int> ConcaveSurfV;
    if (SurfConcaveE != nullptr)
      for (size_t i = 0; i < SurfConcaveE->size(); i++) {
        ConcaveSurfV.insert((*SurfConcaveE)[i].first);
        ConcaveSurfV.insert((*SurfConcaveE)[i].second);
      }
    std::vector<std::vector<int>> SurfVertFaces;
    // (always: the tangent directions of every surface vertex below)
    {
      SurfVertFaces.resize(SurfVertPos.size());
      for (size_t f = 0; f < SurfFaces.size(); f++)
        for (size_t j = 0; j < SurfFaces[f].size(); j++)
          SurfVertFaces[SurfFaces[f][j]].push_back((int)f);
    }
    std::set<std::pair<int, int>> ConcaveSurfEdges;
    if (SurfConcaveE != nullptr)
      for (size_t i = 0; i < SurfConcaveE->size(); i++)
        ConcaveSurfEdges.insert(
            std::make_pair(std::min((*SurfConcaveE)[i].first,
                                    (*SurfConcaveE)[i].second),
                           std::max((*SurfConcaveE)[i].first,
                                    (*SurfConcaveE)[i].second)));
    int NumConcaveTangentFaces = 0;
    // then get all nodes having one vertex on surface
    for (size_t i = 0; i < TetraInternalFaces.size(); i++) {
      int IndexF = i;
      int sizeF = TetraInternalFaces[IndexF].size();
      assert(sizeF == 3);
      // PREVIOUS (vertex normal, then the concave special case):
      // for (size_t j = 0; j < sizeF; j++) {
      //   int IndexV = TetraInternalFaces[IndexF][j];
      //   if (VerteMap[IndexV] == -1)
      //     continue; // not an external vert
      //   int IndexVSurf = VerteMap[IndexV];
      //   assert(IndexVSurf >= 0);
      //   assert(IndexVSurf < VertNorm.size());

      //   // CONCAVE vertex: tangent only the directions orthogonal to the
      //   // closest directions of all the incident face normals (axis index
      //   // d % 3: orthogonal axes are different axes)
      //   if (ConcaveSurfV.count(IndexVSurf) > 0) {
      //     std::set<int> NormAxes;
      //     for (int sf : SurfVertFaces[IndexVSurf])
      //       NormAxes.insert(
      //           FacesFrameField[IndexF].BestDirectionI(FaceNormals[sf]) % 3);
      //     for (int d = 0; d < 6; d++) {
      //       if (NormAxes.count(d % 3) > 0)
      //         continue;
      //       int IndexN = Field::FrameFieldGraph::NodeOfPolyFrame(IndexF, d);
      //       assert(IndexN >= 0);
      //       assert(IndexN < Facegraph.NumNodes());
      //       Facegraph.NodeType(IndexN) = TangentDomain;
      //     }
      //     // the directions of the OUTWARD normals of the incident faces:
      //     // from the vertex they go along the other side, on the surface
      //     // (two tangent to the feature, two along the faces, two inside):
      //     // tangent too, only their opposites go into the volume. On a
      //     // face with a concave edge, the direction going to that edge is
      //     // its exit (set below, the foil ends there): not tangent
      //     int DToEdge = -1;
      //     {
      //       const std::vector<int> &T = TetraInternalFaces[IndexF];
      //       for (size_t e = 0; e < T.size(); e++) {
      //         int a = VerteMap[T[e]], b = VerteMap[T[(e + 1) % T.size()]];
      //         if ((a < 0) || (b < 0))
      //           continue;
      //         if (ConcaveSurfEdges.count(
      //                 std::make_pair(std::min(a, b), std::max(a, b))) == 0)
      //           continue;
      //         Geo::Point3<ScalarType> Bary =
      //             (VertPos[T[0]] + VertPos[T[1]] + VertPos[T[2]]) /
      //             (ScalarType)3;
      //         Geo::Point3<ScalarType> Mid =
      //             (VertPos[T[e]] + VertPos[T[(e + 1) % T.size()]]) /
      //             (ScalarType)2;
      //         DToEdge = FacesFrameField[IndexF].BestDirectionI(Mid - Bary);
      //       }
      //     }
      //     for (int sf : SurfVertFaces[IndexVSurf]) {
      //       Geo::Point3<ScalarType> NOut = FaceNormals[sf] * OutSign;
      //       int d = FacesFrameField[IndexF].BestDirectionI(NOut);
      //       if (d == DToEdge)
      //         continue;
      //       int IndexN = Field::FrameFieldGraph::NodeOfPolyFrame(IndexF, d);
      //       Facegraph.NodeType(IndexN) = TangentDomain;
      //     }
      //     NumConcaveTangentFaces++;
      //     continue;
      //   }

      //   Geo::Point3<ScalarType> ExitDIr = VertNorm[IndexVSurf];

      //   // get the most aligned direction
      //   int IndexDir = FacesFrameField[IndexF].BestDirectionI(ExitDIr);

      //   // then set the orthogonal one as tangent
      //   std::vector<int> OrthoD;
      //   Field::OrthoFrameDirs(IndexDir, OrthoD);
      //   assert(OrthoD.size() == 4);
      //   for (size_t k = 0; k < OrthoD.size(); k++) {
      //     int IndexD = OrthoD[k];
      //     assert(IndexD >= 0);
      //     assert(IndexD < 6);
      //     int IndexN = Field::FrameFieldGraph::NodeOfPolyFrame(IndexF, IndexD);
      //     assert(IndexN >= 0);
      //     assert(IndexN < Facegraph.NumNodes());
      //     Facegraph.NodeType(IndexN) = TangentDomain;
      //   }
      // }

      // TANGENT DIRECTIONS (no vertex normal, no angle): at a surface vertex
      // of the face, a direction is tangent if it SLIDES ON THE SURFACE
      // there: projected on the plane of an incident surface face, it lies
      // inside the angle of that face at the vertex (and is not the axis of
      // the normal of that face). Flat: the four in the plane; on a convex
      // edge the two along the faces and the two along the edge; on a
      // concave edge the two along the edge and the two going on the faces
      // (only the two entering the volume stay). Also tangent the axes far
      // from all the normals of the incident faces (along a feature edge).
      // The directions of the face going to its concave border edges are
      // its exits (the foil ends there): not tangent
      std::set<int> DToConcave;
      {
        const std::vector<int> &T = TetraInternalFaces[IndexF];
        for (size_t e = 0; e < T.size(); e++) {
          int a = VerteMap[T[e]], b = VerteMap[T[(e + 1) % T.size()]];
          if ((a < 0) || (b < 0))
            continue;
          if (ConcaveSurfEdges.count(
                  std::make_pair(std::min(a, b), std::max(a, b))) == 0)
            continue;
          Geo::Point3<ScalarType> Bary =
              (VertPos[T[0]] + VertPos[T[1]] + VertPos[T[2]]) / (ScalarType)3;
          Geo::Point3<ScalarType> Mid =
              (VertPos[T[e]] + VertPos[T[(e + 1) % T.size()]]) / (ScalarType)2;
          DToConcave.insert(FacesFrameField[IndexF].BestDirectionI(Mid - Bary));
        }
      }
      // ONLY THE VERTICES OF THE BORDER EDGES of the face (an edge on the
      // surface): a face touching the surface at one vertex only goes away
      // from it, its directions do not slide on the surface (on a coarse
      // mesh almost every face touches the surface at a vertex: half of
      // the nodes were tangent, the graph had no arcs left)
      std::set<int> BorderEdgeV;
      for (size_t e = 0; e < (size_t)sizeF; e++) {
        int V0 = TetraInternalFaces[IndexF][e];
        int V1 = TetraInternalFaces[IndexF][(e + 1) % sizeF];
        if (ExtEdges.count(std::make_pair(std::min(V0, V1),
                                          std::max(V0, V1))) > 0) {
          BorderEdgeV.insert(V0);
          BorderEdgeV.insert(V1);
        }
      }
      for (size_t j = 0; j < sizeF; j++) {
        int IndexV = TetraInternalFaces[IndexF][j];
        if (VerteMap[IndexV] == -1)
          continue; // not an external vert
        if (BorderEdgeV.count(IndexV) == 0)
          continue;
        int IndexVSurf = VerteMap[IndexV];
        const Geo::Point3<ScalarType> &PV = SurfVertPos[IndexVSurf];
        // the axes of the normals of the incident surface faces
        std::set<int> NormAxes;
        for (int sf : SurfVertFaces[IndexVSurf])
          NormAxes.insert(
              FacesFrameField[IndexF].BestM3DirectionI(FaceNormals[sf]));
        for (int d = 0; d < 6; d++) {
          if (DToConcave.count(d) > 0)
            continue;
          bool Tang = (NormAxes.count(d % 3) == 0);
          const Geo::Point3<ScalarType> Dir =
              FacesFrameField[IndexF].GetDirection(d);
          for (size_t k = 0; (k < SurfVertFaces[IndexVSurf].size()) && !Tang;
               k++) {
            int sf = SurfVertFaces[IndexVSurf][k];
            // (the axis of its normal: not on its plane)
            if (FacesFrameField[IndexF].BestM3DirectionI(FaceNormals[sf]) ==
                (d % 3))
              continue;
            const std::vector<int> &SF = SurfFaces[sf];
            int pos = -1;
            for (size_t m = 0; m < SF.size(); m++)
              if (SF[m] == IndexVSurf)
                pos = (int)m;
            if (pos < 0)
              continue;
            int va = SF[(pos + 1) % SF.size()];
            int vb = SF[(pos + SF.size() - 1) % SF.size()];
            Geo::Point3<ScalarType> N = FaceNormals[sf];
            N.Normalize();
            Geo::Point3<ScalarType> Dp = Dir - N * Geo::Dot(Dir, N);
            Geo::Point3<ScalarType> Ea = SurfVertPos[va] - PV;
            Geo::Point3<ScalarType> Eb = SurfVertPos[vb] - PV;
            ScalarType S0 = Geo::Dot(Geo::Cross(Ea, Dp), N);
            ScalarType S1 = Geo::Dot(Geo::Cross(Dp, Eb), N);
            ScalarType SAB = Geo::Dot(Geo::Cross(Ea, Eb), N);
            // inside the angle (borders included: along the feature edges)
            if (((SAB > 0) && (S0 >= 0) && (S1 >= 0)) ||
                ((SAB < 0) && (S0 <= 0) && (S1 <= 0)))
              Tang = true;
          }
          if (!Tang)
            continue;
          int IndexN = Field::FrameFieldGraph::NodeOfPolyFrame(IndexF, d);
          assert(IndexN >= 0);
          assert(IndexN < Facegraph.NumNodes());
          Facegraph.NodeType(IndexN) = TangentDomain;
        }
        if (ConcaveSurfV.count(IndexVSurf) > 0)
          NumConcaveTangentFaces++;
      }
    }

    if (SurfConcaveE != nullptr)
      std::cout << "M6: " << ConcaveSurfV.size()
                << " concave vertices, " << NumConcaveTangentFaces
                << " face-vertex pairs at them (tangent: the directions "
                   "sliding on the incident surface faces)"
                << std::endl;

    // compute the FF
    std::vector<std::vector<std::vector<int>>> NextF, NextE;
    Geo::getFFAdjacencyNonManifold(TetraInternalFaces, NextF, NextE);

    // set exit when needed
    for (size_t i = 0; i < TetraInternalFaces.size(); i++) {

      int IndexF = i;
      assert(IndexF < FacesFrameField.size());

      // if is an external surface then
      // no exit
      if (FaceMap[IndexF] != -1)
        continue;

      // it can have maximum 3 edges
      assert(NextF[IndexF].size() == 3);

      // for each edge check if on surface
      std::vector<int> BorderLabel;
      std::vector<Geo::Point3<ScalarType>> BorderNorm;
      for (size_t e = 0; e < 3; e++) {
        int IndexLabel = e;
        int IndexV0 = TetraInternalFaces[IndexF][e];
        int IndexV1 = TetraInternalFaces[IndexF][(e + 1) % 3];

        std::pair<int, int> KeyE(std::min(IndexV0, IndexV1),
                                 std::max(IndexV0, IndexV1));
        // in this case is on the border
        if (ExtEdges.count(KeyE) == 0)
          continue;

        // add the edge
        // BorderE.push_back(KeyE);

        BorderLabel.push_back(e);

        // then the normal
        int IndexSurfV0 = VerteMap[IndexV0];
        int IndexSurfV1 = VerteMap[IndexV1];
        assert(IndexSurfV0 >= 0);
        assert(IndexSurfV1 >= 0);
        assert(IndexSurfV0 < VertNorm.size());
        assert(IndexSurfV1 < VertNorm.size());
        // Geo::Point3<ScalarType> Norm0 = VertNorm[IndexV0];
        // Geo::Point3<ScalarType> Norm1 = VertNorm[IndexV1];
        // (VertNorm is on the surface vertices)
        Geo::Point3<ScalarType> Norm0 = VertNorm[IndexSurfV0];
        Geo::Point3<ScalarType> Norm1 = VertNorm[IndexSurfV1];
        Geo::Point3<ScalarType> NormExit = (Norm0 + Norm1);
        NormExit.Normalize();
        // CONCAVE edge: the exit is the normal of one of the two incident
        // surface faces (not their bisector): the one pointing from this
        // face to the edge (the other is the normal of the plane of the
        // face, the face crosses no surface with it)
        // (EVERY border edge, not only the concave ones: the vertex normals
        // and their bisector are not used) the OUTWARD normal of the
        // surface face of the edge closest to the direction from this face
        // to the edge: flat, the normal; convex or concave edge, the face
        // the direction goes through
        std::pair<int, int> KeyS(std::min(IndexSurfV0, IndexSurfV1),
                                 std::max(IndexSurfV0, IndexSurfV1));
        // if (ConcaveSurfEdges.count(KeyS) > 0) {
        if (true) {
          Geo::Point3<ScalarType> Bary(0, 0, 0);
          for (int k = 0; k < 3; k++)
            Bary += VertPos[TetraInternalFaces[IndexF][k]];
          Bary /= (ScalarType)3;
          Geo::Point3<ScalarType> ToEdge =
              (VertPos[IndexV0] + VertPos[IndexV1]) * (ScalarType)0.5 - Bary;
          ScalarType BestDot = -2;
          for (int sf : SurfVertFaces[IndexSurfV0]) {
            // the faces of the edge: both its vertices
            const std::vector<int> &SF = SurfFaces[sf];
            if (std::find(SF.begin(), SF.end(), IndexSurfV1) == SF.end())
              continue;
            Geo::Point3<ScalarType> NOut = FaceNormals[sf] * OutSign;
            ScalarType D = Geo::Dot(NOut, ToEdge);
            if (D > BestDot) {
              BestDot = D;
              NormExit = NOut;
            }
          }
        }
        BorderNorm.push_back(NormExit);
      }
      assert(BorderNorm.size() <= 3);
      if (BorderNorm.size() == 0)
        continue;
      assert(BorderLabel.size() == BorderNorm.size());

      // for each border norm set the best node to exit
      for (size_t k = 0; k < BorderNorm.size(); k++) {
        // get the best direction
        int BestD = FacesFrameField[IndexF].BestDirectionI(BorderNorm[k]);

        int NodeIdx = Field::FrameFieldGraph::NodeOfPolyFrame(IndexF, BestD);
        if (Facegraph.NodeType(NodeIdx) == TangentDomain)
          continue;
        Facegraph.SetExit(NodeIdx, BorderLabel[k]);
      }
    }

    // get candidate connections faces and label
    // PREVIOUS: only the faces sharing an edge (the whole fan of the edge)
    // std::vector<std::pair<int, int>> FaceFaceConnCandidates;
    // std::vector<int> FaceLabelConnCandidates;

    // for (size_t i = 0; i < TetraInternalFaces.size(); i++) {
    //   int IndexF0 = i;
    //   assert(IndexF0 < FacesFrameField.size());

    //   // if is an external surface then
    //   // it has no neigh
    //   if (FaceMap[IndexF0] != -1)
    //     continue;

    //   // it can have maximum 3 edges
    //   assert(NextF[IndexF0].size() == 3);

    //   for (size_t e = 0; e < 3; e++) {
    //     int IndexV0 = TetraInternalFaces[IndexF0][e];
    //     int IndexV1 = TetraInternalFaces[IndexF0][(e + 1) % 3];
    //     std::pair<int, int> KeyE(std::min(IndexV0, IndexV1),
    //                              std::max(IndexV0, IndexV1));

    //     // in this case is on the border,
    //     // then no connections
    //     if (ExtEdges.count(KeyE) > 0)
    //       continue;

    //     // cycle over all the other faces
    //     for (size_t j = 0; j < NextF[IndexF0][e].size(); j++) {

    //       // get the attached face
    //       int IndexF1 = NextF[IndexF0][e][j];

    //       // can't be border we tested before
    //       assert(IndexF1 >= 0);
    //       assert(IndexF1 < TetraInternalFaces.size());
    //       assert(IndexF1 < FacesFrameField.size());

    //       // if is an external surface then
    //       // can't be attached
    //       if (FaceMap[IndexF1] != -1)
    //         continue;

    //       FaceFaceConnCandidates.push_back(
    //           std::pair<int, int>(IndexF0, IndexF1));
    //       FaceLabelConnCandidates.push_back(e);
    //     }
    //   }
    // }

    // the candidate pairs: from each internal face the internal faces
    // reached within JumpRings steps across internal edges (each step: the
    // fan of an edge), with the label of the FIRST edge crossed. Symmetric:
    // the same steps from the other face
    std::vector<std::pair<int, int>> FaceFaceConnCandidates;
    std::vector<int> FaceLabelConnCandidates;
    auto InternalEdge = [&](int F, int e) {
      int IndexV0 = TetraInternalFaces[F][e];
      int IndexV1 = TetraInternalFaces[F][(e + 1) % 3];
      std::pair<int, int> KeyE(std::min(IndexV0, IndexV1),
                               std::max(IndexV0, IndexV1));
      return (ExtEdges.count(KeyE) == 0);
    };
    for (size_t i = 0; i < TetraInternalFaces.size(); i++) {
      int IndexF0 = i;
      assert(IndexF0 < FacesFrameField.size());
      if (FaceMap[IndexF0] != -1)
        continue;
      assert(NextF[IndexF0].size() == 3);
      // face reached -> label of the first edge
      std::map<int, int> Reached;
      Reached[IndexF0] = -1;
      std::vector<std::pair<int, int>> Front;
      for (size_t e = 0; e < 3; e++) {
        if (!InternalEdge(IndexF0, e))
          continue;
        for (size_t j = 0; j < NextF[IndexF0][e].size(); j++) {
          int IndexF1 = NextF[IndexF0][e][j];
          assert(IndexF1 >= 0);
          assert(IndexF1 < TetraInternalFaces.size());
          if (FaceMap[IndexF1] != -1)
            continue;
          if (Reached.insert(std::make_pair(IndexF1, (int)e)).second)
            Front.push_back(std::make_pair(IndexF1, (int)e));
        }
      }
      for (int r = 1; r < JumpRings; r++) {
        std::vector<std::pair<int, int>> Next;
        for (auto &FL : Front)
          for (size_t e = 0; e < 3; e++) {
            if (!InternalEdge(FL.first, e))
              continue;
            for (size_t j = 0; j < NextF[FL.first][e].size(); j++) {
              int IndexF2 = NextF[FL.first][e][j];
              if (FaceMap[IndexF2] != -1)
                continue;
              if (Reached.insert(std::make_pair(IndexF2, FL.second)).second)
                Next.push_back(std::make_pair(IndexF2, FL.second));
            }
          }
        Front.swap(Next);
      }
      for (auto &RL : Reached) {
        if (RL.second < 0)
          continue;
        FaceFaceConnCandidates.push_back(
            std::pair<int, int>(IndexF0, RL.first));
        FaceLabelConnCandidates.push_back(RL.second);
      }
    }

    // (check) why the arcs are not added
    size_t NumT0 = 0, NumE0 = 0, NumT1 = 0, NumDrift = 0, NumAdded = 0,
           NumTang = 0;
    for (size_t n = 0; n < Facegraph.NumNodes(); n++)
      if (Facegraph.NodeType(n) == TangentDomain)
        NumTang++;
    // then explore all possible pairs
    for (size_t i = 0; i < FaceFaceConnCandidates.size(); i++) {
      int Face0 = FaceFaceConnCandidates[i].first;
      int Face1 = FaceFaceConnCandidates[i].second;
      assert(Face0 >= 0);
      assert(Face1 >= 0);
      assert(Face0 != Face1);
      assert(Face0 < TetraInternalFaces.size());
      assert(Face1 < TetraInternalFaces.size());
      int IndexLabel = FaceLabelConnCandidates[i];
      for (size_t d = 0; d < 6; d++) {
        // int NeighD =
        //     FacesFrameField[Face0].FollowDirection(FacesFrameField[Face1], d);
        // (the TRANSPORT of the state: the direction of Face1 closest to
        // the direction d of Face0. F.FollowDirection(G, d) is the index
        // in F of the direction d of G: the call above gave the index in
        // Face0 of the direction d of Face1, right only when the matching
        // of the two frames is its own inverse, wrong for a rotation of 90
        // or 120 degrees between their indices)
        int NeighD =
            FacesFrameField[Face1].FollowDirection(FacesFrameField[Face0], d);
        int Node0 = Field::FrameFieldGraph::NodeOfPolyFrame(Face0, d);
        int Node1 = Field::FrameFieldGraph::NodeOfPolyFrame(Face1, NeighD);

        if (Facegraph.NodeType(Node0) == TangentDomain) {
          NumT0++;
          continue;
        }
        if (Facegraph.NodeType(Node0) == ExitDomain) {
          NumE0++;
          continue;
        }
        if (Facegraph.NodeType(Node1) == TangentDomain) {
          NumT1++;
          continue;
        }

        ScalarType Weight;

        // check if can connect
        // Geo::Point3<ScalarType> FrameDir =
        //     FacesFrameField[Face0].GetDirection(d);
        // SYMMETRIC: the drift measured on the MEAN of the direction of
        // Face0 and the one carried to Face1 (before: on Face0 only, the
        // arc back measured on Face1: an arc could exist in one sense and
        // not in the other, with another weight). The reverse arc has the
        // opposite mean direction and the opposite step: same angle, same
        // arc, same weight
        Geo::Point3<ScalarType> FrameDir =
            FacesFrameField[Face0].GetDirection(d) +
            FacesFrameField[Face1].GetDirection(NeighD);
        if (!(FrameDir.Norm() > 0))
          continue;
        FrameDir.Normalize();
        bool canConnect =
            CanConnectM6(VertPos, TetraInternalFaces[Face0],
                         TetraInternalFaces[Face1], FrameDir, MaxDrift, Weight);
        if (!canConnect) {
          NumDrift++;
          continue;
        }
        NumAdded++;
        // Facegraph.AddNeighbour(Node0, Node1, IndexLabel, Weight);
        // (the oriented direction is followed, never reversed: the
        // Reverse flag of the arcs added to the graph since)
        Facegraph.AddNeighbour(Node0, Node1, IndexLabel, Weight, false);
      }
    }

    std::cout << "M6: " << Facegraph.NumNodes() << " nodes, " << NumTang
              << " tangent; " << FaceFaceConnCandidates.size()
              << " face pairs (jump rings " << JumpRings << "); arcs: "
              << NumAdded << " added, not added " << NumT0
              << " from a tangent node, " << NumE0 << " from an exit node, "
              << NumT1 << " to a tangent node, " << NumDrift
              << " drift over " << MaxDrift << " deg" << std::endl;

    InitAlignW(Facegraph, VertPos, TetraInternalFaces, FacesFrameField);
  }

};

} // namespace Geo
#endif
