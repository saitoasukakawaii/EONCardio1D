#pragma once

// Numerical controls shared by the host and device boundary solvers.
inline constexpr int maxIterWK3 = 500;
inline constexpr double NREPSWK3 = 1e-12;
inline constexpr int maxIter = 1000;
inline constexpr double NREPS = 1e-8;
inline constexpr double initial_step_bound = 20.0;
inline constexpr double line_search_damping = 0.6;
inline constexpr int max_line_search_steps = 10;

inline constexpr double gravity = 9.81;
inline constexpr double Lr = 0.01;
