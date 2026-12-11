// Output formatting for the command-line tool. The analyses never print; everything user-visible goes through here.
#pragma once
#include <filesystem>

#include "analysis.hpp"

void write_csv(const std::filesystem::path& path, const Table& t);
void print_op(const Circuit& c, const Eigen::VectorXd& x);
void print_poles(const std::vector<cd>& poles);
void print_stats(const LuStats& s);
void print_tran_stats(const TranStats& s);
void print_reduce(const Rom& r, int unknowns);
