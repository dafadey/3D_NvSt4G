#pragma once
#include "CL_helpers.h"
#include "data_type.h"

struct nvst {
  static unsigned int get_nbl(int n);
  
  opencl* ocl{};
  opencl_data<real>* ocl_data{};
  
  bool init(int dev=-1);

  ~nvst();

  int nx{111}, ny{111}, nz{111}, np{11}; // number of n cells along each dim, thus currents are +1 bigger in size along corresponding dim (e.g. jx has dims of [nz][ny][nx+1]
  real Lx{1.}, Ly{1.}, Lz{1.};
  real dx_1, dy_1, dz_1;
  real T0{1.}, R{1.}, F{.0}, gamma{.0};
  cl::Buffer n, jx, jy, jz, djx, djy, djz, src, particles, partial_sum;
  std::vector<real> host_n, host_jx, host_jy, host_jz, host_djx, host_djy, host_djz, host_src, host_particles, host_partial_sum;
  cl::Kernel* step_n_kernel{};
  cl::Kernel* step_dj_kernel{};
  cl::Kernel* step_j_kernel{};
  cl::Kernel* step_j_bc_kernel{};
  cl::Kernel* advance_particles_kernel{};
  cl::Kernel* partial_sum_kernel{};
  
  void set_data();
  
  bool get_data();
  bool get_particles();
  bool get_partial_sum();
  
  bool step_n(real dt);

  bool step_dj(real dt);
              
  bool step_j(real dt);

  bool step_j_bc();
  
  bool advance_particles(real dt);

  bool calc_partial_sum(int nx, int ny, int nz, int x0, int x1, int y0, int y1, int z0, int z1, cl::Buffer& buff);

};
