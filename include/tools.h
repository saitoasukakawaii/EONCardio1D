//
// Copyright (c) Ying He, Huimin Chen, TFBLAB group, 
//               Dalian University of Technology.
//
// All Rights Reserved.
//
//
//
//----------------------------------------------------------------------
//
//     Some tool functions.
//     
//----------------------------------------------------------------------

#pragma once
#include <iostream>
#include <vector>
#include <fstream>
#include <string>
#include <filesystem>
#include <yaml-cpp/yaml.h>

// a Auxiliary function to output std::vector
template<typename T>
std::ostream &operator << (std::ostream& os, const std::vector<T> &vec){
    for(auto it=vec.begin();it!=vec.end();++it){
        os << *it << " ";
    }
    return os;
}

template<typename T>
std::vector<T> operator+(const std::vector<T> &vec, const T value){
    std::vector<T> tmp(vec.size());
    for(size_t i=0;i<vec.size();++i){
        tmp[i] = vec[i] + value;
    }
    return tmp;
}

template std::vector<double> operator+(const std::vector<double> &, const double );
template std::vector<float> operator+(const std::vector<float> &, const float );
template std::vector<int> operator+(const std::vector<int> &, const int );



inline
bool CreateDirectoryRecursive(std::string const & dirName, std::error_code & err)
{
    err.clear();
    if (!std::filesystem::create_directories(dirName, err))
    {
        if (std::filesystem::exists(dirName))
        {
            // The folder already exists:
            err.clear();
            return true;    
        }
        return false;
    }
    return true;
}


inline
void genTemplateYaml(const std::string &templateName) {

    std::error_code err;
    if (!CreateDirectoryRecursive("input/", err))
    {
        // Report the error:
        std::cerr << "CreateDirectoryRecursive FAILED, err: " << err.message() << std::endl;
    }

    // Create the root YAML node
    YAML::Node config;

    // Add project name and inlet file
    config["project_name"] = "template";
    config["write_results"] = YAML::Load("[P, A, u]");


    // Add blood properties
    config["blood"]["rho"] = 1060.0;
    config["blood"]["mu"] = "4.0e-3";

    // Add solver parameters
    config["solver"]["Ccfl"] = 0.9;
    config["solver"]["OMP_NUM_THREADS"] = 1;
    config["solver"]["cycles"] = 4;
    config["solver"]["dt"] = "5e-5";
    config["solver"]["Period"] = 1.1;


    // Add network information (with a sequence of networks)
    YAML::Node network = YAML::Node(YAML::NodeType::Sequence);
    YAML::Node network_entry;
    network_entry["label"] = "common_carotid_artery";
    network_entry["sn"] = 1;
    network_entry["tn"] = 2;
    network_entry["L"] = 126.0e-3;
    network_entry["E"] = 700.0e3;
    network_entry["R0"] = 2.6485e-3;
    network_entry["h0"] = 0.24e-3;
    network_entry["gamma_profile"] = 2;
    network_entry["outletType"] = "wk3";
    network_entry["R1"] = 2.4875e8;
    network_entry["R2"] = 1.8697e9;
    network_entry["Cc"] = 1.7529e-10;

    network.push_back(network_entry);
    config["network"] = network;

    // Write to YAML file
    std::ofstream fout("input/"+templateName);
    if (fout.is_open()) {
        fout << config;
        fout.close();
        std::cout << "Template YAML file written successfully!" << std::endl;
    } else {
        std::cerr << "Failed to write YAML file!" << std::endl;
    }

    return ;
}

inline
void copyNodeFiltered(const YAML::Node& src, YAML::Node& dst, const std::vector<std::string>& excludeKeys) {
    if (!src) return;

    if (src.IsScalar()) {
        dst = src;
    } else if (src.IsSequence()) {
        for (auto it : src) {
            YAML::Node child;
            copyNodeFiltered(it, child, excludeKeys);
            if (child) dst.push_back(child);
        }
    } else if (src.IsMap()) {
        for (auto it = src.begin(); it != src.end(); ++it) {
            std::string key = it->first.as<std::string>();
            // 如果在排除列表中则跳过
            if (std::find(excludeKeys.begin(), excludeKeys.end(), key) != excludeKeys.end()) {
                continue;
            }
            YAML::Node child;
            copyNodeFiltered(it->second, child, excludeKeys);
            if (child) dst[key] = child;
        }
    }
}
