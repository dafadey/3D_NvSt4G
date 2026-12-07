#include <cmath>

#include "point.h"

Point operator+(const Point& a, const Point& b) {
  Point p;
  for(int i=0;i<3;i++)
    p[i] = a[i] + b[i];
  return p;
}

Point operator-(const Point& a, const Point& b) {
  Point p;
  for(int i=0;i<3;i++)
    p[i] = a[i] - b[i];
  return p;
}

double operator*(const Point& a, const Point& b) {
  double p{};
  for(int i=0;i<3;i++)
    p += a[i]*b[i];
  return p;
}

Point operator*(const Point& a, double b) {
  Point p;
  for(int i=0;i<3;i++)
    p[i] = a[i]*b;
  return p;
}

Point operator/(const Point& a, double b) {
  Point p;
  double f=1./b;
  for(int i=0;i<3;i++)
    p[i] = a[i]*f;
  return p;
}

Point operator*(double a, const Point& b) {
  Point p;
  for(int i=0;i<3;i++)
    p[i] = a*b[i];
  return p;
}

Point operator^(const Point& a, const Point& b) {
  return Point{a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}

double norm2(const Point& a) {
  double p = a*a;
  return p;
}

double norm(const Point& a) {
  return std::sqrt(norm2(a));
}

Point& normalize(Point& a) {
  double f = 1./norm(a);
  for(int i=0;i<3;i++)
    a[i] *= f;
  return a;
}

Point normalize(const Point& a) {
  Point res = a;
  return normalize(res);
}

Point max(const Point& p0, const Point& p1) {
  Point res;
  for(int i=0;i<3;i++)
    res[i] = std::max(p0[i], p1[i]);
  return res;
}

Point min(const Point& p0, const Point& p1) {
  Point res;
  for(int i=0;i<3;i++)
    res[i] = std::min(p0[i], p1[i]);
  return res;
}

std::ostream& operator<<(std::ostream& o, const Point& p) {
  o << '(' << p[0] << ',' << p[1] << ',' << p[2] << ')';
  return o;
}
