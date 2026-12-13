//
// Copyright (c) Ying He, Huimin Chen, TFBLAB group, 
//               Dalian University of Technology.
//
// All Rights Reserved.
//
//
//
//--------------------------------------------------------------------
//
//     Eigen function to find roots of nonlinear equations.
//     use in junction node coupling.
//     
//--------------------------------------------------------------------


#ifndef SOLVERPARAMETERS_H
#define SOLVERPARAMETERS_H
#include <Eigen/Core>
#include <Eigen/LU>
#include <unsupported/Eigen/NonLinearOptimization>
#include <unsupported/Eigen/NumericalDiff>
#include <stdexcept>
#include <string>
#include <cmath>
#include <exception>

const int maxIterWK3 =500;
const double NREPSWK3 = 1e-12;
const int maxIter =1000;
const double NREPS = 1e-8;
const double initial_step_bound = 20.0;
const double line_search_damping = 0.6;
const int max_line_search_steps = 10;

const double gravity = 9.81;
const double Lr = 0.01;

inline void requireRoot(int node, int status, const Eigen::VectorXd &u) {
    const int n = static_cast<int>(u.size());
    if (status != 1 || !u.allFinite() || (u.tail(n/2).array() <= 0.0).any()) {
        throw std::runtime_error("Invalid junction solution at node " +
            std::to_string(node) + ", status=" + std::to_string(status));
    }
}

inline void requireArea(int node, bool ok, double area) {
    if (!ok || !std::isfinite(area) || area <= 0.0)
        throw std::runtime_error("Boundary solve failed at node " + std::to_string(node));
}


template<typename _Scalar, int NX = Eigen::Dynamic, int NY = Eigen::Dynamic>
struct Functor {
    typedef _Scalar Scalar;
    enum {
        InputsAtCompileTime = NX,
        ValuesAtCompileTime = NY
    };
    typedef Eigen::Matrix<Scalar, InputsAtCompileTime, 1> InputType;
    typedef Eigen::Matrix<Scalar, ValuesAtCompileTime, 1> ValueType;
    typedef Eigen::Matrix<Scalar, ValuesAtCompileTime, InputsAtCompileTime> JacobianType;

    int m_inputs, m_values;
    Functor(): m_inputs(InputsAtCompileTime), m_values(ValuesAtCompileTime) {}
    Functor(int inputs, int values) : m_inputs(inputs), m_values(values) {}
    int inputs() const { return m_inputs; }
    int values() const { return m_values; }
};

inline
void thomas (double *a, double *b, double *c, double *x, int n)
{
    const double EPS=1e-18;
    int i;
    double g = 0;
    if(std::abs(b[0])<EPS) {
        std::cerr << "...singular in thomas exit...\n";
        exit (0);
    }
    c[0] = c[0]/b[0];
    x[0] = x[0]/b[0];
    for ( int i=1; i<n; ++i)
    {
        g = (b[i]-a[i]*c[i-1]);
        if(std::abs(g)<EPS) {
            std::cerr << "...singular in thomas exit...\n";
            exit (0);
        }
        c[i] /= g;
        x[i] = (x[i]-a[i]*x[i-1])/g;
    }
    for (int i=n-2; i>=0; --i)
    {
        x[i] = x[i]-c[i]*x[i+1];
    }
}
#endif //SOLVERPARAMETERS_H
