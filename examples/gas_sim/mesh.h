// Copyright (c) 2026 Artuom Buyanov
// Licensed under the MIT License. See LICENSE file in the project root for full license information.
#pragma once

#include <string>
#include <vector>
#include <array>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <tuple>
#include <cmath>
#include <limits>
#include <unordered_map>

#include "point.h"

namespace mesh {

using index = int; 
using OrientedItem = std::pair<index, bool>;

enum class CellType {
    Triangle, Quadrangle, Tetrahedron, Pyramid, Wedge, Hexahedron, Unknown
};

enum class KElementType { Shell, Solid, Unknown };

/// Raw mesh data structure. Uses 0-based indexing internally.
struct KMesh {
    std::vector<Point> nodes;
    
    struct Element {
        int materialId;
        KElementType type;
        std::vector<int> nodeIds; // 0-based indices
        Element() : materialId(0), type(KElementType::Unknown) {}
    };
    std::vector<Element> elements;
};

// Custom hash for std::vector<index> to use in unordered_map
struct VectorHash {
    std::size_t operator()(const std::vector<int>& v) const {
        std::size_t seed = v.size();
        for (auto& i : v) {
            seed ^= i + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        }
        return seed;
    }
};

// Custom hash for std::array<index, 2> to use in unordered_map
struct ArrayIndexHash {
    std::size_t operator()(const std::array<index, 2>& arr) const {
        std::size_t h1 = std::hash<index>()(arr[0]);
        std::size_t h2 = std::hash<index>()(arr[1]);
        return h1 ^ (h2 + 0x9e3779b9 + (h1 << 6) + (h1 >> 2));
    }
};

// Custom hash for std::tuple<long long, long long, long long>
struct TupleHash {
    std::size_t operator()(const std::tuple<long long, long long, long long>& t) const {
        std::size_t h1 = std::hash<long long>()(std::get<0>(t));
        std::size_t h2 = std::hash<long long>()(std::get<1>(t));
        std::size_t h3 = std::hash<long long>()(std::get<2>(t));
        std::size_t seed = h1;
        seed ^= h2 + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        seed ^= h3 + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        return seed;
    }
};

bool readKMesh(const std::string& filename, KMesh& mesh);

} // namespace mesh

typedef std::array<Point, 2> BBox;

void getBB(mesh::KMesh& msh, BBox& bb);

Point toNewBox(const Point& p, const std::array<Point,2>& fromBox, const std::array<Point,2>& toBox);
