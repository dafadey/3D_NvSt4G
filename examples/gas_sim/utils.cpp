#include <omp.h>

#include <limits>

#include "utils.h"

static double dim = 1.;

static bool faceOrientation(const Point& A, const Point& B, const Point& C, const Point& p) {
  if(A == B || A == C || B == C)
    return true;
  return ((B - A) ^ (C - A)) * (p - A) <= 2.2e-7 * dim;
}

const std::array<std::array<int,4>,6> tet_faces = {{{0, 2, 1,-1}, {0, 1, 3,-1}, {1, 2, 3,-1}, {0, 3, 2,-1}, {-1,-1,-1,-1}, {-1,-1,-1,-1}}};
const std::array<std::array<int,4>,6> pyr_faces = {{{3, 2, 1, 0}, {0, 1, 4,-1}, {1, 2, 4,-1}, {2, 3, 4,-1}, {3, 0, 4,-1}, {-1,-1,-1,-1}}};
const std::array<std::array<int,4>,6> prism_faces = {{{0, 2, 1,-1}, {3, 4, 5,-1}, {0, 1, 4, 3}, {1, 2, 5, 4}, {2, 0, 3, 5}, {-1,-1,-1,-1}}};
const std::array<std::array<int,4>,6> hex_faces = {{{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}}};

static bool insideElem(const mesh::KMesh& msh, const mesh::KMesh::Element& el, const Point& q) {
  const std::array<std::array<int,4>,6>* faces;
  mesh::CellType type;
  int nunq = 1;

  for(;nunq<el.nodeIds.size();nunq++)
    if(el.nodeIds[nunq] == el.nodeIds[nunq - 1])
      break;
  //std::cout << "nunq=" << nunq << '\n';

  if(nunq == 4)
    type = mesh::CellType::Tetrahedron;
  if(nunq == 5) {
    if(el.nodeIds[5] == el.nodeIds[6])
      type = mesh::CellType::Pyramid;
    else
      type = mesh::CellType::Hexahedron; // actually a wedge = degenerated hexahedron
  }
  if(nunq == 6)
    type = mesh::CellType::Wedge;
  if(nunq == 8)
    type = mesh::CellType::Hexahedron;
  
  
  if(type == mesh::CellType::Tetrahedron)
    faces = &tet_faces;
  if(type == mesh::CellType::Pyramid)
    faces = &pyr_faces;
  if(type == mesh::CellType::Wedge)
    faces = &prism_faces;
  if(type == mesh::CellType::Hexahedron)
    faces = &hex_faces;
  
  #define ND(X) (msh.nodes[el.nodeIds[f[X]]])
  bool ins = true;
  for(auto& f : *faces) {
    if(f[0] == -1 || !ins)
      continue;
    ins &= faceOrientation(ND(0), ND(1), ND(2), q);
    if(f[3] == -1 || !ins)
      continue;
    ins &= faceOrientation(ND(2), ND(3), ND(0), q);
  }
  #undef ND
  return ins;
}

void addMeshTo(nvst& h, std::vector<real>& tgt, const mesh::KMesh& msh, real value) {
  std::cout << "base size : " << msh.elements.size() << '\n';
  BBox nbb {Point{RMAX, RMAX, RMAX}, Point{-RMAX, -RMAX, -RMAX}};
  for(auto& nd : msh.nodes) {
    nbb[0] = min(nbb[0], nd);
    nbb[1] = max(nbb[1], nd);
  }
  
  dim = norm(nbb[1] - nbb[0]);
  
  #pragma omp parallel for
  for(auto& el : msh.elements) {
    if(el.nodeIds.size() != 8)
      continue;
    BBox ebb {Point{RMAX, RMAX, RMAX}, Point{-RMAX, -RMAX, -RMAX}};
    for(int i=0;i<8;i++) {
      auto& n = msh.nodes[el.nodeIds[i]];
      ebb[0] = min(ebb[0], n);
      ebb[1] = max(ebb[1], n);
    }
    int i0 = std::floor((real) ebb[0][0] * h.dx_1);
    int j0 = std::floor((real) ebb[0][1] * h.dy_1);
    int k0 = std::floor((real) ebb[0][2] * h.dz_1);
    int i1 = std::ceil((real) ebb[1][0] * h.dx_1);
    int j1 = std::ceil((real) ebb[1][1] * h.dy_1);
    int k1 = std::ceil((real) ebb[1][2] * h.dz_1);
    i0 = std::max(0,i0);
    j0 = std::max(0,j0);
    k0 = std::max(0,k0);
    i1 = std::min(h.nx-1,i1);
    j1 = std::min(h.ny-1,j1);
    k1 = std::min(h.nz-1,k1);
    
    for(int k=k0;k<=k1;k++) {
      for(int j=j0;j<=j1;j++) {
        for(int i=i0;i<=i1;i++) {
          Point q = {((real) i + .5) / h.dx_1, ((real) j + .5) / h.dy_1, ((real) k + .5) / h.dz_1};
          if(tgt[i+j*h.nx+k*h.nx*h.ny] != (real) -1. && insideElem(msh, el, q))
            tgt[i+j*h.nx+k*h.nx*h.ny] = value;
        }
      }
    }
  }
}

bool checkNAN(const std::vector<real>& v) {
  bool res=false;
  #pragma omp parallel for
  for(int i=0;i<v.size();i++) {
    if(v[i]!=v[i])
      res=true;
  }
  return res;
}

bool nan(const nvst& h) {
  bool res=false;
  res |= checkNAN(h.host_n);
  res |= checkNAN(h.host_jx);
  res |= checkNAN(h.host_jy);
  res |= checkNAN(h.host_jz);
  return res;
}

real getNatSource(const nvst& h) {
  static std::vector<real> nmax_partial;
  static std::vector<int> count_partial;
  if(nmax_partial.size() != h.nz-2) {
    nmax_partial.resize(h.nz-2);
    count_partial.resize(h.nz-2);
  }
  for(int k=1;k<h.nz-1;k++) {
    nmax_partial[k] = (real) .0;
    count_partial[k] = 0;
  }
  #pragma omp parallel for
  for(int k=1;k<h.nz-1;k++) {
    for(int j=1;j<h.ny-1;j++) {
      for(int i=1;i<h.nx-1;i++) {
        int addr = i + j*h.nx + k*h.nx*h.ny;
        if(h.host_src[addr] == (real) .0 || h.host_n[addr] < (real) .0)
          continue;
        nmax_partial[k] += h.host_n[addr];
        count_partial[k]++;
      }
    }
  }
  
  real navg=.0;
  int count=0;
  for(auto& v : nmax_partial)
    navg += v;
  for(auto& v : count_partial)
    count += v;
  return navg / (real) count;
}
