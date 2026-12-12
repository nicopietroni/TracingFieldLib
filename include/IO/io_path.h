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

#ifndef IO_PATH
#define IO_PATH

#include "../field_graph/graph_cross_field.h"
#include "../point3.h"
#include <IO/file_path_functions.h>
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <iomanip>

// DEBUG (save paths): saves the paths as edges in OBJ format; every pair of
// consecutive nodes of a path becomes an edge between their mesh vertices.
// Only the vertices used by the paths are saved (renumbered).
template <class ScalarType>
inline bool WriteCrossPathAsOBJ(const std::string &filename,
                           const std::vector<Geo::Point3<ScalarType>> &VertPos,
                           const std::vector<std::vector<int>> &Path,
                           bool writeInfo = true) {
  if (writeInfo)
    std::cout << "Saving:" << filename.c_str() << std::endl;

  // new index of each mesh vertex in the saved file (-1 = not used)
  std::vector<int> NewIndexV(VertPos.size(), -1);
  std::vector<Geo::Point3<ScalarType>> PathPos;
  auto GetNewIndex = [&](int IndexV) {
    if (NewIndexV[IndexV] == -1) {
      NewIndexV[IndexV] = (int)PathPos.size();
      PathPos.push_back(VertPos[IndexV]);
    }
    return NewIndexV[IndexV];
  };

  std::vector<std::pair<int, int>> Edges;
  for (size_t i = 0; i < Path.size(); i++) {
    // nothing to connect
    if (Path[i].size() < 2)
      continue;

    for (size_t j = 0; j < Path[i].size() - 1; j++) {
      int IndexV0 = Field::CrossFieldGraph::ElemOfNode(Path[i][j]);
      int IndexV1 = Field::CrossFieldGraph::ElemOfNode(Path[i][j + 1]);
      assert(IndexV0 >= 0);
      assert(IndexV0 < (int)VertPos.size());
      assert(IndexV1 >= 0);
      assert(IndexV1 < (int)VertPos.size());

      // two nodes on the same vertex (only the direction changes)
      if (IndexV0 == IndexV1)
        continue;

      Edges.push_back(
          std::pair<int, int>(GetNewIndex(IndexV0), GetNewIndex(IndexV1)));
    }
  }

  WriteOBJ(filename, PathPos, Edges);
  return true;
}


inline bool WritePath(const std::string &filename,
                      const std::vector<std::vector<int>> &Path,
                      bool writeInfo = true) {
  if (writeInfo)
    std::cout << "Saving:" << filename.c_str() << std::endl;

  std::ofstream outfile(filename);
  if (!outfile) {
    std::cerr << "Error: Could not open file " << filename.c_str() << std::endl;
    return false; // Failed to open the file
  }

  for (size_t i = 0; i < Path.size(); i++) {
    outfile << "P " << i << "\n";
    if (!outfile) {
      return false; // Write operation failed
    }
    for (size_t j = 0; j < Path[i].size(); j++)
      outfile << Path[i][j] << "\n";
  }

  outfile.close();
  return true;
}

// NEW: as WritePath, with a mark on the header of the paths flagged in
// IsSharp ("P <i> S" instead of "P <i>"; the other lines are unchanged, so
// the readers of the old format that read the header line as a whole still
// work)
inline bool WritePath(const std::string &filename,
                      const std::vector<std::vector<int>> &Path,
                      const std::vector<bool> &IsSharp,
                      bool writeInfo = true) {
  if (writeInfo)
    std::cout << "Saving:" << filename.c_str() << std::endl;

  std::ofstream outfile(filename);
  if (!outfile) {
    std::cerr << "Error: Could not open file " << filename.c_str() << std::endl;
    return false;
  }

  for (size_t i = 0; i < Path.size(); i++) {
    outfile << "P " << i;
    if ((i < IsSharp.size()) && IsSharp[i])
      outfile << " S";
    outfile << "\n";
    if (!outfile)
      return false;
    for (size_t j = 0; j < Path[i].size(); j++)
      outfile << Path[i][j] << "\n";
  }

  outfile.close();
  return true;
}

// NEW: as WritePath, with a mark (a string, empty for none) on the header of
// each path: "P <i> <Mark>"
inline bool WritePath(const std::string &filename,
                      const std::vector<std::vector<int>> &Path,
                      const std::vector<std::string> &Marks,
                      bool writeInfo = true) {
  if (writeInfo)
    std::cout << "Saving:" << filename.c_str() << std::endl;

  std::ofstream outfile(filename);
  if (!outfile) {
    std::cerr << "Error: Could not open file " << filename.c_str() << std::endl;
    return false;
  }

  for (size_t i = 0; i < Path.size(); i++) {
    outfile << "P " << i;
    if ((i < Marks.size()) && (!Marks[i].empty()))
      outfile << " " << Marks[i];
    outfile << "\n";
    if (!outfile)
      return false;
    for (size_t j = 0; j < Path[i].size(); j++)
      outfile << Path[i][j] << "\n";
  }

  outfile.close();
  return true;
}

// NEW: the paths as positions, independent from the mesh. For each path:
//   P <i> [<Mark>]
//   V <n>        then n lines "x y z"
//   E <m>        then m lines "a b" (indices of the points of this path,
//                0-based)
// A closed path (first vertex == last vertex) has its points once and the
// closing edge (n-1, 0); repeated consecutive vertices are skipped.
template <class ScalarType>
inline bool WritePathPositions(const std::string &filename,
                               const std::vector<Geo::Point3<ScalarType>> &VertPos,
                               const std::vector<std::vector<int>> &Path,
                               const std::vector<std::string> &Marks,
                               bool writeInfo = true) {
  if (writeInfo)
    std::cout << "Saving:" << filename.c_str() << std::endl;

  std::ofstream outfile(filename);
  if (!outfile) {
    std::cerr << "Error: Could not open file " << filename.c_str() << std::endl;
    return false;
  }
  outfile.precision(10);

  for (size_t i = 0; i < Path.size(); i++) {
    // the vertices, without consecutive repetitions
    std::vector<int> Seq;
    for (size_t j = 0; j < Path[i].size(); j++)
      if (Seq.empty() || (Seq.back() != Path[i][j]))
        Seq.push_back(Path[i][j]);
    bool Closed = ((Seq.size() > 2) && (Seq.front() == Seq.back()));
    if (Closed)
      Seq.pop_back();

    outfile << "P " << i;
    if ((i < Marks.size()) && (!Marks[i].empty()))
      outfile << " " << Marks[i];
    outfile << "\n";

    outfile << "V " << Seq.size() << "\n";
    for (size_t j = 0; j < Seq.size(); j++) {
      assert(Seq[j] >= 0);
      assert(Seq[j] < (int)VertPos.size());
      const Geo::Point3<ScalarType> &P = VertPos[Seq[j]];
      outfile << P.X << " " << P.Y << " " << P.Z << "\n";
    }

    size_t NumE = (Seq.size() < 2) ? 0 : (Closed ? Seq.size() : Seq.size() - 1);
    outfile << "E " << NumE << "\n";
    for (size_t j = 0; j < NumE; j++)
      outfile << j << " " << (j + 1) % Seq.size() << "\n";
    if (!outfile)
      return false;
  }

  outfile.close();
  return true;
}

// NEW: the paths independent from the mesh, with shared points:
//   V <n>        then n lines "x y z": all the points used by the paths, once
//                (a vertex shared by several paths is written once)
//   P <i> [<Mark>]
//   then one point index per line (0-based, in the V list); a closed path
//   repeats its first point at the end (as WritePath)
// repeated consecutive vertices are skipped.
template <class ScalarType>
inline bool WritePathPoints(const std::string &filename,
                            const std::vector<Geo::Point3<ScalarType>> &VertPos,
                            const std::vector<std::vector<int>> &Path,
                            const std::vector<std::string> &Marks,
                            bool writeInfo = true) {
  if (writeInfo)
    std::cout << "Saving:" << filename.c_str() << std::endl;

  // the points, in order of first use
  std::map<int, int> PointIndex;
  std::vector<int> PointVert;
  std::vector<std::vector<int>> PathPoints(Path.size());
  for (size_t i = 0; i < Path.size(); i++)
    for (size_t j = 0; j < Path[i].size(); j++) {
      int IndexV = Path[i][j];
      assert(IndexV >= 0);
      assert(IndexV < (int)VertPos.size());
      if ((j > 0) && (Path[i][j - 1] == IndexV))
        continue;
      if (PointIndex.count(IndexV) == 0) {
        PointIndex[IndexV] = (int)PointVert.size();
        PointVert.push_back(IndexV);
      }
      PathPoints[i].push_back(PointIndex[IndexV]);
    }

  std::ofstream outfile(filename);
  if (!outfile) {
    std::cerr << "Error: Could not open file " << filename.c_str() << std::endl;
    return false;
  }
  outfile.precision(10);

  outfile << "V " << PointVert.size() << "\n";
  for (size_t i = 0; i < PointVert.size(); i++) {
    const Geo::Point3<ScalarType> &P = VertPos[PointVert[i]];
    outfile << P.X << " " << P.Y << " " << P.Z << "\n";
  }
  for (size_t i = 0; i < PathPoints.size(); i++) {
    outfile << "P " << i;
    if ((i < Marks.size()) && (!Marks[i].empty()))
      outfile << " " << Marks[i];
    outfile << "\n";
    for (size_t j = 0; j < PathPoints[i].size(); j++)
      outfile << PathPoints[i][j] << "\n";
  }
  if (!outfile)
    return false;
  outfile.close();
  return true;
}

template <class ScalarType>
inline bool
WriteCrossGraphPath(const std::string &filename,
                    const std::vector<Geo::Point3<ScalarType>> &VertPos,
                    const std::vector<std::vector<int>> &Separatrix,
                    bool writeInfo = true) {
  if (writeInfo)
    std::cout << "Saving:" << filename.c_str() << std::endl;

  std::ofstream outfile(filename);
  if (!outfile) {
    std::cerr << "Error: Could not open file " << filename.c_str() << std::endl;
    return false; // Failed to open the file
  }

  std::map<Geo::Point3<ScalarType>, int> PosIdx;
  std::vector<Geo::Point3<ScalarType>> PathPos;
  std::vector<std::vector<int>> PathIdx;
  for (size_t i = 0; i < Separatrix.size(); i++) {
    PathIdx.resize(PathIdx.size()+1);
    for (size_t j = 0; j < Separatrix[i].size(); j++) {
      int currNode = Separatrix[i][j];
      int currVert = Field::CrossFieldGraph::ElemOfNode(currNode);
      assert(currVert >= 0);
      assert(currVert < VertPos.size());
      Geo::Point3<ScalarType> Pos = VertPos[currVert];
      if (PosIdx.count(Pos) > 0) {
        int IndexPathV = PosIdx[Pos];
        assert(IndexPathV < PathPos.size());
        PathIdx.back().push_back(IndexPathV);
        continue;
      }
      PathPos.push_back(Pos);
      int IndexPathV = PathPos.size() - 1;
      PosIdx[Pos] = IndexPathV;
      PathIdx.back().push_back(IndexPathV);
    }
  }

  outfile << "numV " << PathPos.size() << "\n";
  for (size_t i = 0; i < PathPos.size(); i++) {
    Geo::Point3<ScalarType> CurrPos = PathPos[i];
    outfile << "v " << CurrPos.X << " " << CurrPos.Y << " " << CurrPos.Z << "\n";
  }

  outfile << "numP " << PathIdx.size() << "\n";
  for (size_t i = 0; i < PathIdx.size(); i++) {
    outfile << "p " << i << "\n";
    outfile << "numV " << PathIdx[i].size() << "\n";
    for (size_t j = 0; j < PathIdx[i].size(); j++) {
      outfile << PathIdx[i][j] << "\n";
    }
  }

  outfile.close();
  return true;
}

#endif
