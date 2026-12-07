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
  
  typedef std::array<real,3> trajectory_point;
  typedef std::vector<trajectory_point> trajectory_type;
  
  mesh::KMesh case_msh;
  mesh::readKMesh("geo/case.k", case_msh);

  std::string valve_type_postfix="nail";
  if(argc>2)
    valve_type_postfix = argv[2];
  mesh::KMesh valve_msh;
  mesh::readKMesh("geo/valve_"+valve_type_postfix+".k", valve_msh);

  mesh::KMesh source_msh;
  mesh::readKMesh("geo/source_cyl.k", source_msh);
  
  BBox bb {Point{RMAX, RMAX, RMAX}, Point{-RMAX, -RMAX, -RMAX}};
  
  mesh::KMesh bb_msh;
  mesh::readKMesh("geo/bb.k", bb_msh);

  getBB(bb_msh, bb);
  
  std::cout << "bbox is " << bb[0] << " x " << bb[1] << '\n';
  
  double small_edge = (std::min(bb[1][0]-bb[0][0],bb[1][1]-bb[0][1]),bb[1][2]-bb[0][2]);
  Point center = .5 * (bb[0] + bb[1]);
  
  BBox clipbb {center-.5*Point{small_edge,small_edge,small_edge}, center+.5*Point{small_edge,small_edge,small_edge}};

  std::cout << "clip is " << clipbb[0] << " x " << clipbb[1] << '\n';
  
  BBox simBox = {Point{0,0,0}, Point{1.,1.,1.}};
  
  for(int i=0;i<case_msh.nodes.size();i++)
    case_msh.nodes[i] = toNewBox(case_msh.nodes[i], clipbb, simBox);

  for(int i=0;i<valve_msh.nodes.size();i++)
    valve_msh.nodes[i] = toNewBox(valve_msh.nodes[i], clipbb, simBox);

  for(int i=0;i<source_msh.nodes.size();i++)
    source_msh.nodes[i] = toNewBox(source_msh.nodes[i], clipbb, simBox);
  
  //now input k is in simBox coordinates
  
  real T0 = 3.3;
//  real R = 0.0003;
  real R = 0.0005;
//  real R = 0.0007;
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

  for(auto& n : h.host_n)
    n = (real) .5;
  std::cout << "base size : " << case_msh.elements.size() << '\n';
  addMeshTo(h, h.host_n, case_msh);

  std::cout << "valve size : " << valve_msh.elements.size() << '\n';
  addMeshTo(h, h.host_n, valve_msh);

  std::cout << "source size : " << source_msh.elements.size() << '\n';
  addMeshTo(h, h.host_n, source_msh, (real) 0.7);
  
  //addMeshTo(h, h.host_src, source_msh, (real) 2.7); // sphere source
  addMeshTo(h, h.host_src, source_msh, (real) 2.2);
  //addMeshTo(h, h.host_src, source_msh, (real) 3.1);
  //addMeshTo(h, h.host_src, source_msh, (real) 2.6);

  std::cout << "generating particles..." << std::flush;
  for(int ip=0;ip<h.np;ip++) {
    while(true) {
      int i = rand() % h.nx;
      int j = rand() % h.ny;
      int k = rand() % h.nz;
      if(h.host_src[i+j*h.nx+k*h.nx*h.ny] > (real) .0) {  
        h.host_particles[ip] = (real) i / h.dx_1;
        h.host_particles[ip + h.np] = (real) j / h.dy_1;
        h.host_particles[ip + 2 * h.np] = (real) k / h.dz_1;
        break;
      }
    }
  }
  std::cout << "done!\n";

  h.set_data();
  
  std::vector<real> n_2D_xy_slice(h.nx*h.ny);
  std::vector<real> jx_2D_xy_slice((h.nx+1)*h.ny);
  std::vector<real> jy_2D_xy_slice(h.nx*(h.ny+1));
  std::vector<real> jz_2D_xy_slice(h.nx*h.ny);
  
  std::vector<trajectory_type> trajectories(h.np);
  std::vector<real> nAtSource_history;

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
    if(c%8)
      continue;
    h.get_data();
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
    
    nAtSource_history.push_back(getNatSource(h));
    
    fadey_draw(n_2D_xy_slice.data(), h.nx, h.ny, 0);
    fadey_draw(jx_2D_xy_slice.data(), h.nx+1, h.ny, 1);
    fadey_draw(jy_2D_xy_slice.data(), h.nx, h.ny+1, 2);
    fadey_draw(jz_2D_xy_slice.data(), h.nx, h.ny, 3);
#endif
  }
  
  fadey_close();
  
  std::ofstream of("trajectories.dat");
  int tcount = trajectories.size();
  int tsize = trajectories[0].size();
  of.write((const char*) &tcount, sizeof(tcount));
  of.write((const char*) &tsize, sizeof(tsize));
  for(auto& t : trajectories)
    of.write((const char*) t.data(), t.size()*sizeof(trajectory_point));

/*
  of << "lines: trajectories\n";
  for(auto& t : trajectories) {
    for(int i=0;i<t.size()-1;i++) {
      if(t[i+1][0] != t[i+1][0] || t[i+1][1] != t[i+1][1] || t[i+1][2] != t[i+1][2])
        break;
      of << '(' << t[i][0] << ',' << t[i][1] << ',' << t[i][2] << ") (" << t[i+1][0] << ',' << t[i+1][1] << ',' << t[i+1][2] << ") (" << (real) i / (real) (t.size()-1) << ",0,0)\n";
    }
  }
*/
  of.close();



  of.open("nAtSource.txt");
  for(auto& n : nAtSource_history)
    of << n << '\n';
  of.close();

  std::cout << "namx = " << nAtSource_history.back() << '\n';
  
  return 0;
}
