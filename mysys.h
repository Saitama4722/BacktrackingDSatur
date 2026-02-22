#ifndef MYSYS_H
#define MYSYS_H

#include <cstdint>
#include <iostream>
#include <string>

inline void die(const std::string& msg) {
  std::cerr << msg << std::endl;
  std::exit(1);
}

#endif