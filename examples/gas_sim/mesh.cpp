// Copyright (c) 2026 Artuom Buyanov
// Licensed under the MIT License. See LICENSE file in the project root for full license information.
#include <stdexcept>
#include <unordered_map>

#include "mesh.h"

namespace mesh {

namespace {
    std::string trim(const std::string& str) {
        size_t first = str.find_first_not_of(" \t\r\n");
        if (std::string::npos == first) return "";
        size_t last = str.find_last_not_of(" \t\r\n");
        return str.substr(first, last - first + 1);
    }
}

bool readKMesh(const std::string& filename, KMesh& mesh) {
    std::ifstream file(filename);
    if (!file.is_open()) return false;
    
    mesh.nodes.clear();
    mesh.elements.clear();
    
    // Local map to convert original file IDs to 0-based vector indices
    std::unordered_map<int, int> originalToNewId;
    
    enum Section { NONE, NODE, SHELL, SOLID } currentSection = NONE;
    std::string line;

    while (std::getline(file, line)) {
        std::string trimmed = trim(line);
        if (trimmed.empty() || trimmed[0] == '#' || trimmed[0] == '$') continue;
        if (trimmed[0] == '*') {
            if (trimmed == "*NODE") currentSection = NODE;
            else if (trimmed.find("*ELEMENT_SHELL") == 0 || trimmed.find("*ELEMENT_2D") == 0) currentSection = SHELL;
            else if (trimmed.find("*ELEMENT_SOLID") == 0 || trimmed.find("*ELEMENT_3D") == 0) currentSection = SOLID;
            else if (trimmed.find("*ELEMENT") == 0) currentSection = SOLID;
            else if (trimmed == "*END") break;
            continue;
        }
        
        std::stringstream ss(trimmed);
        std::string token;
        
        if (currentSection == NODE) {
            int origId = 0; double x = 0, y = 0, z = 0;
            try {
                std::getline(ss, token, ','); origId = std::stoi(trim(token));
                std::getline(ss, token, ','); x = std::stod(trim(token));
                std::getline(ss, token, ','); y = std::stod(trim(token));
                std::getline(ss, token, ','); z = std::stod(trim(token));
                
                if (originalToNewId.find(origId) == originalToNewId.end()) {
                    originalToNewId[origId] = static_cast<int>(mesh.nodes.size());
                    mesh.nodes.push_back({x, y, z});
                }
            } catch (...) { continue; }
        } else if (currentSection == SHELL || currentSection == SOLID) {
            int elemId = 0, matId = 0;
            try {
                std::getline(ss, token, ','); elemId = std::stoi(trim(token));
                std::getline(ss, token, ','); matId = std::stoi(trim(token));
                
                KMesh::Element elem;
                elem.materialId = matId;
                elem.type = (currentSection == SHELL) ? KElementType::Shell : KElementType::Solid;
                
                while (std::getline(ss, token, ',')) {
                    std::string t = trim(token);
                    if (!t.empty()) {
                        int origNid = std::stoi(t);
                        auto it = originalToNewId.find(origNid);
                        if (it != originalToNewId.end()) {
                            elem.nodeIds.push_back(it->second); // Store 0-based index
                        }
                    }
                }
                if (elem.nodeIds.size() >= 3) {
                    mesh.elements.push_back(elem);
                }
            } catch (...) { continue; }
        }
    }
    return true;
}

} // namespace mesh

void getBB(mesh::KMesh& msh, BBox& bb) {
  #pragma omp parallel for  
  for(auto& el : msh.elements)
  {
    if(el.nodeIds.size() != 8)
      continue;
    for(int id : el.nodeIds) {
      auto& n = msh.nodes[id];
      bb[0] = min(bb[0], n);
      bb[1] = max(bb[1], n);
    }
    //Point q = .25 * (msh.nodes[el.nodeIds[0]] + msh.nodes[el.nodeIds[1]] + msh.nodes[el.nodeIds[2]] + msh.nodes[el.nodeIds[3]]);
    //insideTet(msh.nodes[el.nodeIds[0]], msh.nodes[el.nodeIds[1]], msh.nodes[el.nodeIds[2]], msh.nodes[el.nodeIds[3]], q);
  }
}

Point toNewBox(const Point& p, const std::array<Point,2>& fromBox, const std::array<Point,2>& toBox) {
  Point pp = p - fromBox[0];
  Point fromBoxDiag = fromBox[1] - fromBox[0];
  Point toBoxDiag = toBox[1] - toBox[0];
  
  for(int i=0;i<3;i++)
    pp[i] *= toBoxDiag[i] / fromBoxDiag[i];
    
  return pp + toBox[0];
}
