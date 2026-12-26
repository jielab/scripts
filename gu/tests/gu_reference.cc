// SPDX-License-Identifier: GPL-3.0-only
// Same upstream text path as IBDmix main.cc with --more-stats and GU
// thresholds.
#include "IBDmix/Genotype_Reader.h"
#include "IBDmix/IBD_Collection.h"
#include <fstream>
#include <iostream>
int main(int argc, char **argv) {
  std::ifstream gt(argv[1]), mask(argv[2]), samples;
  Genotype_Reader input(&gt, &mask, 0.01, 0.002, 2, 1e-200, 1);
  input.initialize(samples, "");
  IBD_Collection output(4, true);
  output.initialize(input);
  output.add_recorder(IBD_Collection::Recorder::counts);
  std::cout << "ID\tchrom\tstart\tend\tslod";
  output.writeHeader(std::cout);
  std::cout << '\n';
  while (input.update())
    output.update(input, std::cout);
  output.purge(std::cout);
}
