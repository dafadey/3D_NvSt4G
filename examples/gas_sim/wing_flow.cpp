#include <string>
#include <iostream> 
#include <limits> 
#include <fstream> 
#include <stdio.h>
#include <stdlib.h>

#include "utils.h"
#include "simpledraw2D.h"

int main(int argc, char** argv) {
  std::string copy_clkernel = std::string("cp ") + NVSTPATH + "nvst_kernels.cl .";
  system(copy_clkernel.c_str());
  std::string copy_datatype = std::string("cp ") + NVSTPATH + "data_type.h .";
  system(copy_datatype.c_str());
  
  #define PARSE(X)  if(help) std::cout << " --" << #X; \
                    else {\
                      std::cout << "parsing: " << #X << '\n'; \ 
                      for(int i=1;i<argc;i++) { \
                        int iii=0; std::string key; \
                        for(;argv[i][iii] != 0; iii++) { \
                          if(argv[i][iii] == '-') continue; \
                          if(argv[i][iii] == '=' || argv[i][iii] == ' ') break; \
                          key += argv[i][iii]; \
                        } \
                        iii++; std::string arg; \
                        for(; argv[i][iii] != 0; iii++) { \
                          if(argv[i][iii] != '\"') arg += argv[i][iii]; \
                        } \
                        if(key == #X) { \
                          std::stringstream ss(arg); \
                          std::cout << "setting " << key << " = " << arg << '\n' << std::flush; \
                          ss >> X; \
                        } \
                      } \
                    }
  real jmax = 0.22;
  int dev = 0;
  std::string wing;
  std::string box;
  std::string output;
  int step_count = 13;
  std::string trajfile = "trajectories.dat";
  double tsat = .208;
  int ntraj=33333;
  std::cout << "parsing arguments...\n";
  bool help=false;
  if(argc>1 && (std::string(argv[1])=="--help" || std::string(argv[1])=="-h"))
    help = true;
  if(help)
    std::cout << "USAGE:";
  PARSE(dev);
  PARSE(wing);
  PARSE(box);
  PARSE(step_count);
  PARSE(tsat);
  PARSE(output);
  //PARSE(trajfile);
  //PARSE(forcefile);
  PARSE(ntraj);
  PARSE(jmax);
  #undef PARSE
  if(help) {
    std::cout << '\n';
    return 0;
  }
  
  trajfile = "traj_" + output + ".dat";

  typedef std::array<real,3> trajectory_point;
  typedef std::vector<trajectory_point> trajectory_type;
  
  mesh::KMesh wing_msh;
  if(wing != "none") {
    mesh::readKMesh(wing, wing_msh);
    if(wing_msh.nodes.size() == 0) {
      std::cerr << "error reading wing file\n";
      return -1;
    }
  }

  
  BBox bb {Point{RMAX, RMAX, RMAX}, Point{-RMAX, -RMAX, -RMAX}};
  
  mesh::KMesh bb_msh;
  mesh::readKMesh(box, bb_msh);

  if(bb_msh.nodes.size() == 0) {
    std::cerr << "error reading box file\n";
    return -1;
  }

  getBB(bb_msh, bb);
  
  std::cout << "bbox is " << bb[0] << " x " << bb[1] << '\n';
  
  Point dim;
  for(int i=0;i<3;i++)
    dim[i] = bb[1][i]-bb[0][i];
  
  double dimMax = std::max(std::max(dim[0],dim[1]),dim[2]);
  
  Point center = .5 * (bb[0] + bb[1]);
  
  BBox clipbb {center-.5*dim, center+.5*dim};

  std::cout << "clip is " << clipbb[0] << " x " << clipbb[1] << '\n';
  
  BBox simBox = {Point{0,0,0}, dim / dimMax};
  
  for(int i=0;i<wing_msh.nodes.size();i++)
    wing_msh.nodes[i] = toNewBox(wing_msh.nodes[i], clipbb, simBox);

  //now input k is in simBox coordinates
  
  real T0 = 1.1;
//  real R = 0.0003;
  real R = 0.00028;
//  real R = 0.0007;
  real n0 = .7;
  
  nvst h;
  nvstHelper h_h(&h);
  
  h.np = ntraj;
  h.Lx = dim[0]/dimMax;
  h.Ly = dim[1]/dimMax;
  h.Lz = dim[2]/dimMax;
  h.nx=303; //63 is ok for J1900
  h.ny=303 * h.Ly/h.Lx;
  h.nz=303 * h.Lz/h.Lx;

  std::cout << "box idim is " << h.nx << 'x' << h.ny << 'x' << h.nz << '\n';

  double F0 = 13.13;

  h.T0 = T0;
  h.R = R;
  h.F = F0;
  h.gamma = 22222.1;
  
  if(!h.init(dev))
    return -1;

//  real dt = 0.0003;
  real dt = std::min(.025/h.dx_1, .25/(h.R*h.dx_1*h.dx_1));

  for(auto& n : h.host_n)
    n = (real) n0;

  if(wing!="none") {
    std::cout << "wing size : " << wing_msh.elements.size() << '\n';
    addMeshTo(h, h.host_n, wing_msh);
  }
  double t=0;
  double src_x0 = .05;
  double src_x1 = .95;
  double measure_jx_x0 = .05;
  double measure_jx_x1 = .15;
  
  for(int k=0;k<h.nz;k++) { 
    for(int j=0;j<h.ny;j++) { 
      for(int i=0;i<h.nx;i++)
        h.host_src[i+j*h.nx+k*h.nx*h.ny] = .0;
      for(int i=0;i<int((double) h.nx * src_x0);i++)
        h.host_src[i+j*h.nx+k*h.nx*h.ny] = n0;
      for(int i=int((double) h.nx * src_x1);i<h.nx;i++)
        h.host_src[i+j*h.nx+k*h.nx*h.ny] = n0;
    }
  }  

  std::cout << "generating particles..." << std::flush;
  for(int ip=0;ip<h.np;ip++) {
    while(true) {
      int i = rand() % h.nx;
      int j = rand() % h.ny;
      int k = rand() % h.nz;
      //if(h.host_src[i+j*h.nx+k*h.nx*h.ny] > (real) .0) {  
        h.host_particles[ip] = (real) i / h.dx_1;
        h.host_particles[ip + h.np] = (real) j / h.dy_1;
        h.host_particles[ip + 2 * h.np] = (real) k / h.dz_1;
        break;
      //}
    }
  }
  std::cout << "done!\n";

  h.set_data();
    
  std::vector<real> n_2D_xy_slice(h.nx*h.ny);
  std::vector<real> jx_2D_xy_slice((h.nx+1)*h.ny);
  std::vector<real> jy_2D_xy_slice(h.nx*(h.ny+1));
  std::vector<real> jz_2D_xy_slice(h.nx*h.ny);
  
  std::vector<trajectory_type> trajectories(h.np);

  fadey_init(13,13,4);
    
  for(int c=0;c<step_count;c++) {
    //std::cout << c << ' ' << std::flush;
    if(!h.step_n(dt)) {
      std::cout << "failed to run n kernel\n";
      break;
    }
    if(!h.step_j_bc()) {
      std::cout << "failed to run bc kernel\n";
      break;
    }
    if(!h.step_dj(dt)) {
      std::cout << "failed to run dj kernel\n";
      break;
    }
    if(!h.step_j(dt)) {
      std::cout << "failed to run j kernel\n";
      break;
    }
    if(!h.advance_particles(dt)) {
      std::cout << "failed to run particles kernel\n";
      break;
    }
    
    if(!h.calc_partial_sum(h.nx+1, h.ny, h.nz, int(h.nx*measure_jx_x0), int(h.nx*measure_jx_x1),0,h.ny-1,0,h.nz-1, h.jx)) {
      std::cout << "failed to run partial kernel\n";
      break;
    }
    
    h.get_partial_sum();
        
    double jx_avg = 0;
    for(auto v : h.host_partial_sum)
      jx_avg += v;
    jx_avg /= (double) ((int(h.nx*measure_jx_x1)-int(h.nx*measure_jx_x0)+1) * h.ny * h.nz);
    if(jx_avg < jmax * (1.-std::exp(-std::pow(t/tsat, 2.0)))) {
      if(h.F == (real) 0)
        h.step_dj_kernel = nullptr; // force reinitialize and update input data
      h.F = F0;
      std::cout << '*';
    } else {
      if(h.F != (real) .0)
        h.step_dj_kernel = nullptr;
      h.F = .0;
      std::cout << ' ';
    }
    
    if(c % 16 == 0) {
      h.get_particles();
      for(int id=0; id<h.np; id++)
        trajectories[id].push_back({h.host_particles[id], h.host_particles[id+h.np], h.host_particles[id+2*h.np]});
    }

    t += dt;
    
    if(c % 8)
      continue;

    if(!h.get_data())
      break;
    
    std::cout << "t=" << t << "   jx_avg=" << jx_avg << '\n';

#ifdef SIMPLEDRAW

    for(int j=0;j<h.ny;j++){
      for(int i=0;i<h.nx;i++)
        n_2D_xy_slice[i+j*h.nx] = h.host_n[i+j*h.nx+(h.nz>>1)*h.nx*h.ny];
    }
    for(int j=0;j<h.ny;j++){
      for(int i=0;i<h.nx+1;i++)
        jx_2D_xy_slice[i+j*(h.nx+1)] = h.host_jx[i+j*(h.nx+1)+(h.nz>>1)*(h.nx+1)*h.ny];
    }
    for(int j=0;j<h.ny+1;j++){
      for(int i=0;i<h.nx;i++)
        jy_2D_xy_slice[i+j*h.nx] = h.host_jy[i+j*h.nx+(h.nz>>1)*h.nx*(h.ny+1)];
    }
    for(int j=0;j<h.ny;j++){
      for(int i=0;i<h.nx;i++)
        jz_2D_xy_slice[i+j*h.nx] = h.host_jz[i+j*h.nx+(h.nz>>1)*h.nx*h.ny];
    }
    if(nan(h)) {
      std::cout << "got nan!\n";
      break;
    }
    
    fadey_draw(n_2D_xy_slice.data(), h.nx, h.ny, 0);
    fadey_draw(jx_2D_xy_slice.data(), h.nx+1, h.ny, 1);
    fadey_draw(jy_2D_xy_slice.data(), h.nx, h.ny+1, 2);
    fadey_draw(jz_2D_xy_slice.data(), h.nx, h.ny, 3);
    
#endif
  }
  
  fadey_close();
  
  {
    std::ofstream of(trajfile);
    int tcount = trajectories.size();
    int tsize = trajectories[0].size();
    of.write((const char*) &tcount, sizeof(tcount));
    of.write((const char*) &tsize, sizeof(tsize));
    for(auto& t : trajectories)
      of.write((const char*) t.data(), t.size()*sizeof(trajectory_point));
    of.close();
  }
   
  return 0;
}
