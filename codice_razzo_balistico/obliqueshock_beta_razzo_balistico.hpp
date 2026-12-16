#pragma once
#include <string>
#include <vector>

double obliqueshock_beta_razzo_balistico(double M, double delta, double gamma, const std::string& tipo = "debole");
std::vector<double> obliqueshock_beta_razzo_balistico(const std::vector<double>& M, double delta, double gamma, const std::string& tipo = "debole");
