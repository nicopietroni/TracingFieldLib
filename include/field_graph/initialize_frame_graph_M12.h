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

#ifndef INITIALIZE_FRAME_GRAPH_M12
#define INITIALIZE_FRAME_GRAPH_M12

#include "graph_frame_field.h"
#include "label_graph.h"
#include <cassert>
#include <iostream>
#include <vector>

namespace Geo {

// M12 GRAPH: the state of a node is (face, oriented direction, NORMAL of the
// sheet). A direction d of the frame lies on two sheets, whose normals are
// the two other axes: the M6 node (face, d) does not know on which of them
// it walks, two paths on different sheets reaching the same face with the
// same direction were the same node (the Dijkstra kept one). Here each M6
// node is split in two, one per normal, and an arc carries BOTH the
// direction and the normal with the field: a path stays on its sheet by
// construction.
// Built FROM the M6 graph (M6LabelGraphInitialize::InitM6): the same arcs,
// labels, weights, node types, exits, enabled nodes; each arc split in two,
// the normal carried with FollowDirection (the axis of the arriving frame
// closest to the normal of the leaving one). Node of (f, d, k):
// f * 12 + d * 2 + k, k selects the normal among the two axes other than
// the axis of d (k = 0 the smaller axis index, k = 1 the larger)
template <class ScalarType, class FrameType> class M12LabelGraph {
public:
  typedef LabelNeighOrientedGraph<ScalarType> GraphType;

  static int NodeOf(const int Face, const int Dir, const int Slot) {
    return Face * 12 + Dir * 2 + Slot;
  }
  static int FaceOfNode(const int N) { return N / 12; }
  static int DirOfNode(const int N) { return (N % 12) / 2; }
  static int SlotOfNode(const int N) { return N % 2; }

  // the axis (0..2) of the normal of slot k for the direction d
  static int NormalAxis(const int Dir, const int Slot) {
    const int A = Dir % 3;
    const int Lo = (A == 0) ? 1 : 0;
    const int Hi = (A == 2) ? 1 : 2;
    return (Slot == 0) ? Lo : Hi;
  }
  static int NormalAxisOfNode(const int N) {
    return NormalAxis(DirOfNode(N), SlotOfNode(N));
  }

  // the slot of the normal axis for the direction d (-1: the axis of d)
  static int SlotOfAxis(const int Dir, const int Axis) {
    if (Axis == (Dir % 3))
      return -1;
    return (NormalAxis(Dir, 0) == Axis) ? 0 : 1;
  }

  // the M12 node of the M6 node n6 with the normal axis Axis (-1 if Axis is
  // the axis of its direction)
  static int FromM6Node(const int N6, const int Axis) {
    const int F = Field::FrameFieldGraph::PolyOfNode(N6);
    int D = -1;
    for (int d = 0; d < 6; d++)
      if (Field::FrameFieldGraph::NodeOfPolyFrame(F, d) == N6)
        D = d;
    if (D < 0)
      return -1;
    const int K = SlotOfAxis(D, Axis);
    return (K < 0) ? -1 : NodeOf(F, D, K);
  }

  static void FromM6(const GraphType &G6,
                     const std::vector<FrameType> &FacesFrameField,
                     GraphType &G12) {
    const int NumFaces = (int)FacesFrameField.size();
    G12.Clear();
    G12.AllocateNodes(NumFaces * 12, 3);
    G12.NodeW.assign(NumFaces * 12, 0);
    size_t NumArcs = 0, NumDegenerate = 0;
    std::vector<int> NN;
    std::vector<ScalarType> NW;
    std::vector<bool> NA;
    for (int F = 0; F < NumFaces; F++)
      for (int D = 0; D < 6; D++) {
        const int N6 = Field::FrameFieldGraph::NodeOfPolyFrame(F, D);
        if ((N6 < 0) || (N6 >= (int)G6.NumNodes()))
          continue;
        for (int K = 0; K < 2; K++) {
          const int N12 = NodeOf(F, D, K);
          // type, weight, enabled, exits of the M6 node
          G12.NodeType(N12) = G6.NodeType(N6);
          if (N6 < (int)G6.NodeW.size())
            G12.NodeW[N12] = G6.NodeW[N6];
          if (!G6.IsEnabled(N6))
            G12.DisableNode(N12);
          for (int L = 0; L < 3; L++)
            if (G6.IsExitLabel(N6, L))
              G12.SetExit(N12, L);
        }
        // the arcs, one per normal: the normal carried to the next face
        for (int L = 0; L < 3; L++) {
          G6.AllNeigh(N6, L, NN, NW, NA);
          for (size_t i = 0; i < NN.size(); i++) {
            const int F1 = Field::FrameFieldGraph::PolyOfNode(NN[i]);
            int D1 = -1;
            for (int d = 0; d < 6; d++)
              if (Field::FrameFieldGraph::NodeOfPolyFrame(F1, d) == NN[i])
                D1 = d;
            if (D1 < 0)
              continue;
            for (int K = 0; K < 2; K++) {
              const int A0 = NormalAxis(D, K);
              const int A1 =
                  FacesFrameField[F1].FollowDirection(FacesFrameField[F], A0) %
                  3;
              const int K1 = SlotOfAxis(D1, A1);
              // (the normal carried onto the direction: frames too rotated)
              if (K1 < 0) {
                NumDegenerate++;
                continue;
              }
              G12.AddNeighbour(NodeOf(F, D, K), NodeOf(F1, D1, K1), L, NW[i],
                               NA[i], false);
              NumArcs++;
            }
          }
        }
      }
    std::cout << "M12: " << G12.NumNodes() << " nodes, " << NumArcs
              << " arcs (from the M6 graph), " << NumDegenerate
              << " not carried (the normal onto the direction)" << std::endl;
  }
};

} // namespace Geo

#endif
