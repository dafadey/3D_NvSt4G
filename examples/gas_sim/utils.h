#include "mesh.h"
#include <nvst.h>

#ifndef RMAX
  #define RMAX (std::numeric_limits<double>::max())
#endif

void addMeshTo(nvst& h, std::vector<real>& tgt, const mesh::KMesh& msh, real value=-1.);

bool checkNAN(const std::vector<real>& v);

bool nan(const nvst& h);

real getNatSource(const nvst& h);

struct nvstHelper {
  nvstHelper(nvst* _nvst) : nvst_ptr(_nvst) {}
  
  nvst* nvst_ptr{};
};
