#pragma once

#include <ostream>
#include <array>

//#define USE_GLM_POINTS

#ifdef USE_GLM_POINTS
typedef glm::vec<3,double> Point;
#else
typedef std::array<double, 3> Point;
#endif

Point operator+(const Point& a, const Point& b);
Point operator-(const Point& a, const Point& b);

Point operator*(const Point& a, double b);
Point operator/(const Point& a, double b);
Point operator*(double a, const Point& b);

double operator*(const Point& a, const Point& b);

Point operator^(const Point& a, const Point& b);

double norm2(const Point& a);
double norm(const Point& a);

Point& normalize(Point& a);

Point normalize(const Point& a);


Point max(const Point& p0, const Point& p1);

Point min(const Point& p0, const Point& p1);

std::ostream& operator<<(std::ostream& o, const Point& p);
