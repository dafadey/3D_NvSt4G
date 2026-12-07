#include <string>
#include <iostream> 
#include <limits> 
#include <fstream> 

#include "utils.h"
#include "simpledraw2D.h"


int main(int argc, char** argv) {
  std::string copy_clkernel = std::string("cp ") + NVSTPATH + "nvst_kernels.cl .";
  system(copy_clkernel.c_str());
  std::string copy_datatype = std::string("cp ") + NVSTPATH + "data_type.h .";
  system(copy_datatype.c_str());
  
  int step_count = 13;
  if(argc > 1)
    step_count = atoi(argv[1]); 
  
  typedef std::vector<std::array<real,3>> trajectory_type;
  mesh::KMesh msh;
  mesh::readKMesh("base.k", msh);

  mesh::KMesh vmsh;
  mesh::readKMesh("valve.k", vmsh);
  
  BBox bb {Point{RMAX, RMAX, RMAX}, Point{-RMAX, -RMAX, -RMAX}};
  
  getBB(msh, bb);
  
  std::cout << "bbox is " << bb[0] << " x " << bb[1] << '\n';
  
  double small_edge = (std::min(bb[1][0]-bb[0][0],bb[1][1]-bb[0][1]),bb[1][2]-bb[0][2]);
  Point center = .5 * (bb[0] + bb[1]);
  
  BBox clipbb {center-.5*Point{small_edge,small_edge,small_edge}, center+.5*Point{small_edge,small_edge,small_edge}};

  std::cout << "clip is " << clipbb[0] << " x " << clipbb[1] << '\n';
  
  BBox simBox = {Point{0,0,0}, Point{1.,1.,1.}};
  
  for(int i=0;i<msh.nodes.size();i++)
    msh.nodes[i] = toNewBox(msh.nodes[i], clipbb, simBox);

  for(int i=0;i<vmsh.nodes.size();i++)
    vmsh.nodes[i] = toNewBox(vmsh.nodes[i], clipbb, simBox);
  
  //now input k is in simBox coordinates
  
  real T0 = 3.3;
  real R = 0.0003;
  real n0 = 1.;
  real jmax = 1.1;
  
  nvst h;
  h.nx=303; //63 is ok for J1900
  h.ny=303;
  h.nz=303;
  h.np=3333;
  h.Lx = 1.;
  h.Ly = 1.;
  h.Lz = 1.;
  h.T0 = T0;
  h.R = R;
    
  if(!h.init())
  return -1;

//  real dt = 0.0003;
  real dt = std::min(.05/h.dx_1, .25/(h.R*h.dx_1*h.dx_1));
  
  addMeshTo(h, h.host_n, msh);

  std::cout << "valve size : " << vmsh.elements.size() << '\n';

  addMeshTo(h, h.host_n, vmsh);

  for(int k=0;k<h.nz;k++) {
    for(int j=0;j<h.ny;j++) {
      for(int i=0;i<h.nx;i++) {
        real x = real(i - h.nx/2) / h.dx_1;
        real y = real(j - h.ny/2) / h.dy_1;
        real z = real(k - h.nz/2) / h.dz_1;
        size_t addr = i+j*h.nx+k*h.nx*h.ny;
        if(h.host_n[addr] == (real) -1.)
          continue;
        
        h.host_n[addr] = n0*(.25*tanh(-(x*1.7-z)/0.1)+0.8);

      }
    }
  }

  std::cout << "generating particles..." << std::flush;
  for(int ip=0;ip<h.np;ip++) {
    int i = (int) (.5 * h.dx_1);
    int j = (h.ny>>1) + (rand() % (h.ny>>2)) - (h.ny>>3);
    int k = (h.nz>>1) + (rand() % (h.nz>>2)) - (h.nz>>3);
    h.host_particles[ip] = (real) i / h.dx_1;
    h.host_particles[ip + h.np] = (real) j / h.dy_1;
    h.host_particles[ip + 2 * h.np] = (real) k / h.dz_1;
  }

  h.set_data();
  
  std::vector<real> n_2D_xz_slice(h.nx*h.nz);
  std::vector<real> jx_2D_xz_slice((h.nx+1)*h.nz);
  std::vector<real> jy_2D_xz_slice(h.nx*h.nz);
  std::vector<real> jz_2D_xz_slice(h.nx*(h.nz+1));
  
  std::vector<trajectory_type> trajectories(h.np);

  fadey_init(13,13,4);
  
  for(int c=0;c<step_count;c++) {
    std::cout << c << ' ' << std::flush;
    if(!h.step_n(dt))
      std::cout << "failed to run n kernel\n";
    if(!h.step_dj(dt))
      std::cout << "failed to run dj kernel\n";
    if(!h.step_j(dt))
      std::cout << "failed to run j kernel\n";
    if(!h.advance_particles(dt))
      std::cout << "failed to run particles kernel\n";
    
    if(c%16==0) {
      h.get_particles();
      for(int id=0; id<h.np; id++)
        trajectories[id].push_back({h.host_particles[id], h.host_particles[id+h.np], h.host_particles[id+2*h.np]});
    }
    
#ifdef SIMPLEDRAW
    if(c%3)
      continue;
    h.get_data();
    for(int k=0;k<h.nz;k++){
      for(int i=0;i<h.nx;i++)
        n_2D_xz_slice[i+k*h.nx] = h.host_n[i+(h.ny>>1)*h.nx+k*h.nx*h.ny];
    }
    for(int k=0;k<h.nz;k++){
      for(int i=0;i<h.nx+1;i++)
        jx_2D_xz_slice[i+k*(h.nx+1)] = h.host_jx[i+(h.ny>>1)*(h.nx+1)+k*(h.nx+1)*h.ny];
    }
    for(int k=0;k<h.nz;k++){
      for(int i=0;i<h.nx;i++)
        jy_2D_xz_slice[i+k*h.nx] = h.host_jy[i+(h.ny>>1)*h.nx+k*h.nx*(h.ny+1)];
    }
    for(int k=0;k<h.nz+1;k++){
      for(int i=0;i<h.nx;i++)
        jz_2D_xz_slice[i+k*h.nx] = h.host_jz[i+(h.ny>>1)*h.nx+k*h.nx*h.ny];
    }
    fadey_draw(n_2D_xz_slice.data(), h.nx, h.nz, 0);
    fadey_draw(jx_2D_xz_slice.data(), h.nx+1, h.nz, 1);
    fadey_draw(jy_2D_xz_slice.data(), h.nx, h.nz, 2);
    fadey_draw(jz_2D_xz_slice.data(), h.nx, h.nz+1, 3);
#endif
  }
  
  fadey_close();
  
  std::ofstream of("trajectories.txt");
  of << "lines: trajectories\n";
  for(auto& t : trajectories) {
    for(int i=0;i<t.size()-1;i++)
      of << '(' << t[i][0] << ',' << t[i][1] << ',' << t[i][2] << ") (" << t[i+1][0] << ',' << t[i+1][1] << ',' << t[i+1][2] << ") (" << (real) i / (real) (t.size()-1) << ",0,0)\n";
  }
  of.close();
  
  return 0;
}
