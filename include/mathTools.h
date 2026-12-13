//
// Created by tfblab633 on 2025/11/4.
//

#ifndef TEST_MATHTOOLS_H
#define TEST_MATHTOOLS_H
#pragma once
#include <assert.h>
#include <vector>

inline
double NumericalIntegration(const std::vector<double> &time, const std::vector<double> &data) {
    double result = 0;
    assert(time.size() == data.size() && "two vector should be same length.");
    for (size_t i=0; i<time.size()-1; i++) {
        double dt = time[i+1] - time[i];
        result += ( data[i] + data[i+1] ) * 0.5 * dt;
    }
    return result;
}


inline
double NumericalIntegration(const std::vector<std::vector<double> > &datas) {
    auto &time = datas[0];
    auto &data = datas[1];
    return NumericalIntegration(time, data);
}




#endif //TEST_MATHTOOLS_H