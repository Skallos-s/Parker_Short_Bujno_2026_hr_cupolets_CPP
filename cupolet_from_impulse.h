// File: cupolet_from_impulse.h
// Purpose: Cupolet impulse methods header file
// Author: Daniel Bujno

#ifndef __cupolet_from_impulse_h_
#define __cupolet_from_impulse_h_

#include "hindmarsh_rose.h"

#include <string>
#include <vector>

// Generates impulse function for entire cupolet from control sequence and starting bin.
// Reads in neuron state, dt, number of bins starting bin, control sequence, and save directories.
// Series is time-aligned with multiples of dt.
void create_impulse_function(hindmarsh_rose &neuron, double dt, unsigned int bins, unsigned int start_bin, std::vector<unsigned int> &ctrl, const std::string direc, const std::string bin_rn_direc);

// Generates cupolet from impulse function.
// Generates cupolet from starting bin and impulse series.
// Reads in neuron state, dt, number of bins starting bin, control sequence, and save directories.
void create_time_series_from_impulse(hindmarsh_rose &neuron, double dt, unsigned int bins, unsigned int start_bin, std::vector<unsigned int> &ctrl, const std::string direc, const std::string bin_rn_direc);

// Generates HR system on given range
// Reads in neuron state, dt, number of bins starting bin, and save directories.
void HR_system(hindmarsh_rose &neuron, double dt, unsigned int bins, unsigned int start_bin, double end_time, const std::string direc, const std::string bin_rn_direc);

// Generates cupolet and impulse function from control sequence and starting bin. Runs stabilized cupolet for N times.
// Reads in neuron state, dt, number of bins, starting bin, number of loops N, control sequence, and save directories.
// Series is time-aligned with multiples of dt.
// save_mode for overwriting standard saving convention
void create_cupolet(hindmarsh_rose &neuron, double dt, unsigned int bins, unsigned int start_bin, unsigned int N, std::vector<unsigned int> &ctrl, const std::string direc, const std::string bin_rn_direc, bool save_mode = false);

// Generates impulse curves along a given bin preimage from PS1 onto PS2a. N+1 points are sampled between PS2a and PS2b inclusive
// Reads in neuron state, dt, number of bins, starting bin, whether to kick, and save directories.
void bezier_impulse(hindmarsh_rose &neuron, double dt, unsigned int bins, unsigned int start_bin, unsigned int N, bool kick, const std::string direc, const std::string bin_rn_direc);

// Generates path that dynamical system would take vs Bezier path
// Reads in neuron state, dt, number of bins, starting bin, and save directories.
std::vector<double> compare_paths(hindmarsh_rose &neuron, double dt, unsigned int bins, unsigned int start_bin, const std::string direc, const std::string bin_rn_direc);

// Generates bezier path with kick
// Reads in neuron state, dt, number of bins, starting bin, and save directories.
void bezier_with_kick(hindmarsh_rose &neuron, double dt, unsigned int bins, unsigned int start_bin, const std::string direc, const std::string bin_rn_direc);

//void create_linked_cupolet(hindmarsh_rose &neuron, double dt, unsigned int bins, unsigned int start_bin_driver, unsigned int start_bin_linked, double error, std::vector<unsigned int> &ctrl, const std::string direc, const std::string bin_rn_direc);



#endif
