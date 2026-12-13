#include <yaml-cpp/yaml.h>
#include <cmath>
int main() {
    const auto cfg=YAML::Load("boundary: {type: external, pressure: 120.5}");
    if(cfg["boundary"]["type"].as<std::string>()!="external") return 1;
    if(std::abs(cfg["boundary"]["pressure"].as<double>()-120.5)>1e-12) return 2;
    return 0;
}
