#include <iostream>
#include <fstream>
#include <vector>
#include <array>

#include <geom_view.h>

#include "point.h"
#include "mesh.h"

#define RMAX (std::numeric_limits<double>::max())
typedef std::array<Point, 2> BBox;

typedef float real;
typedef std::array<real,3> trajectory_point;
typedef std::vector<trajectory_point> trajectory_type;

typedef std::array<double,3> Point;

geom_view gv;
std::string shotPrefix = "pic_";
int shotCount = 0;

void makeAshot() {
  gv.reload();
  std::string fmt = shotPrefix+"%05d.png";
  auto size = std::snprintf(nullptr, 0, fmt.c_str(), shotCount);
  std::string filename(size + 1, '\0');
  std::sprintf(&filename[0], fmt.c_str(), shotCount);
  gv.makeShot();
  std::vector<unsigned char> buff;
  int nx, ny;
  gv.getBuffer(nx, ny, buff);
  double cropx=.6;
  double cropy=.6;
  int nnx = nx * cropx;
  int nny = ny * cropy;
  int onx = (nx - nnx) * .5;
  int ony = (ny - nny) * .5;
  std::vector<unsigned char> crop_buff(nnx*nny*3);
  for(int j=0;j<nny;j++) {
    for(int i=0;i<nnx;i++) {
      for(int k=0;k<3;k++)
        crop_buff[(i+j*nnx)*3+k] = buff[((i+onx)+(j+ony)*nx)*3+k];
    }
  }
  geom_view::saveBufferAsPNG(nnx, nny, crop_buff, filename.c_str());
  shotCount++;
}

std::vector<std::string> colors{"(.42,.7,1.)", "(.42,1.,.42)"};
std::vector<mesh::KMesh> scene_meshes;

int main(int argc, char** argv) {
  if(argc < 2) {
    std::cerr << "usage ./do_traj bb.k<mandatory> scene_obj_0.k scene_obj_1.k scene_obj_2.k ...";
    return -1;
  }
  scene_meshes.resize(argc-2);
  for(int i=0;i<argc-2;i++)
    mesh::readKMesh(argv[i+2], scene_meshes[i]);
  
  BBox bb_geo {Point{RMAX, RMAX, RMAX}, Point{-RMAX, -RMAX, -RMAX}};
  
  mesh::KMesh bb_msh;
  mesh::readKMesh(argv[1], bb_msh);

  getBB(bb_msh, bb_geo);
  
  //double small_edge = std::min(std::min(bb_geo[1][0]-bb_geo[0][0],bb_geo[1][1]-bb_geo[0][1]),bb_geo[1][2]-bb_geo[0][2]);
  double max_edge = std::max(std::max(bb_geo[1][0]-bb_geo[0][0],bb_geo[1][1]-bb_geo[0][1]),bb_geo[1][2]-bb_geo[0][2]);
  Point center = .5 * (bb_geo[0] + bb_geo[1]);
  
  BBox clipbb {center-.5*Point{bb_geo[1][0]-bb_geo[0][0],bb_geo[1][1]-bb_geo[0][1],bb_geo[1][2]-bb_geo[0][2]}, center+.5*Point{bb_geo[1][0]-bb_geo[0][0],bb_geo[1][1]-bb_geo[0][1],bb_geo[1][2]-bb_geo[0][2]}};

  BBox simBox = {Point{0,0,0}, Point{(bb_geo[1][0]-bb_geo[0][0])/max_edge,(bb_geo[1][1]-bb_geo[0][1])/max_edge,(bb_geo[1][2]-bb_geo[0][2])/max_edge}};
  
  for(int j=0;j<scene_meshes.size();j++) {
    for(int i=0;i<scene_meshes[j].nodes.size();i++)
      scene_meshes[j].nodes[i] = toNewBox(scene_meshes[j].nodes[i], clipbb, simBox);
  }
  
  // valve
  //Point focal_pos{.563, .44, .591};
  //Point cam_pos{1.856, .134, -.861};
  //Point cam_up{-.192, -.981, .036};
  
  
  // wing side
  //Point focal_pos{.537, .259, .173};
  //Point cam_pos{1.325, .266, 1.007};
  //Point cam_up{.044, .998, -.049};

  // wing back
  Point focal_pos{.505, .268, .209};
  Point cam_pos{1.607, .073, .457};
  Point cam_up{.179, .984, -.023};
  

  std::vector<trajectory_type> traj;
  std::ifstream ifs("trajectories.dat", std::ios_base::binary);
  int tcount;
  int tsize;
  ifs.read((char*) &tcount, sizeof(tcount));
  ifs.read((char*) &tsize, sizeof(tsize));
  traj.resize(tcount);
  for(int i = 0; i < tcount; i++) {
    traj[i].resize(tsize);
    ifs.read((char*) traj[i].data(), traj[i].size() * sizeof(trajectory_point));
  }
  ifs.close();
  std::cout << "count=" << tcount << " traj size=" << tsize << '\n';


  BBox bb {Point{RMAX, RMAX, RMAX}, Point{-RMAX, -RMAX, -RMAX}};

  for(auto& t : traj) {
    for(auto& tp : t) {
      Point pt{tp[0], tp[1], tp[2]};
      bb[0] = min(bb[0], pt);
      bb[1] = max(bb[1], pt);
    }
  }
  
  std::ofstream of("trajectories.txt");
  of << "points: bb\n";
  of << '(' << bb[0][0] << ',' << bb[0][1] << ',' << bb[0][2] << ")\n";
  of << '(' << bb[1][0] << ',' << bb[0][1] << ',' << bb[0][2] << ")\n";
  of << '(' << bb[1][0] << ',' << bb[1][1] << ',' << bb[0][2] << ")\n";
  of << '(' << bb[0][0] << ',' << bb[1][1] << ',' << bb[0][2] << ")\n";
  of << '(' << bb[0][0] << ',' << bb[0][1] << ',' << bb[1][2] << ")\n";
  of << '(' << bb[1][0] << ',' << bb[0][1] << ',' << bb[1][2] << ")\n";
  of << '(' << bb[1][0] << ',' << bb[1][1] << ',' << bb[1][2] << ")\n";
  of << '(' << bb[0][0] << ',' << bb[1][1] << ',' << bb[1][2] << ")\n";
  of.close();

  gv.setOffscreen(800, 800);
  gv.init("trajectories.txt");
  gv.setView(cam_pos, focal_pos, cam_up);
  gv.setBackgroundColor(1., 1., 1.);

  int tseg=42;

  for(int j=0;j<tsize-tseg-1;j+=13)
  {
    std::cout << j << '/' << tsize-tseg-1 << '\n';
    of.open("trajectories.txt");
    
    for(int i=0;i<scene_meshes.size();i++) {
      of << "triangles: " << argv[i+2] << '\n';
      for(auto& el_ : scene_meshes[i].elements) {
        auto el = el_.nodeIds;
        if(el.size() != 4)
          break;
        of << scene_meshes[i].nodes[el[0]] << ' ' << scene_meshes[i].nodes[el[1]] << ' ' << scene_meshes[i].nodes[el[2]] << ' ' << colors[i] << '\n'; 
      }    
    }
    
    of << "lines: trajectories\n";
    double zin = simBox[1][2]*.4;
    for(auto& t : traj) {
      for(int i=j;i<j+tseg;i++) {
        if(t[i+1][0] != t[i+1][0] || t[i+1][1] != t[i+1][1] || t[i+1][2] != t[i+1][2])
          break;
        if(t[i][2]>simBox[1][2]*.5)
          continue;
        Point p0{t[i][0],t[i][1],t[i][2]};
        Point p1{t[i+1][0],t[i+1][1],t[i+1][2]};
        //of << p0 << ' ' << p1 << " (" << (real) i / (real) (t.size()-1) << ",0,0)\n";
        //of << p0 << ' ' << p1 << " (1, 0.3, 0.1)\n";
        if(t[i][2]<zin) {
          double z = std::abs(zin-t[i][2])/zin;
          //z *= .8;
          double r = .42;//.3 + .7 * double(i-j)/(double)tseg;
          double g = .42;//1. - .7 * double(i-j)/(double)tseg;
          double b = .42;//.5;
          r = r * (1.-z)  + z;
          g = g * (1.-z)  + z;
          b = b * (1.-z)  + z;
          of << p0 << ' ' << p1 << " (" << r <<  ", " << g << ", " << b << ")\n";
        } else
          of << p0 << ' ' << p1 << " (.0,.0,.0)\n";
        
      }
    }
    of.close();
    makeAshot();
  }
  return -1;
}
