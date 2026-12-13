#pragma once
#include <yaml-cpp/yaml.h>
#include <stdexcept>
#include <string>

// Defaults apply only to missing keys. A malformed supplied value is an input error.
template<class T>
T configValue(const YAML::Node& section, const char* key, T fallback, const std::string& path) {
    const auto value = section[key];
    if (!value) return fallback;
    try {
        return value.as<T>();
    } catch (const YAML::Exception&) {
        throw std::invalid_argument("Invalid value for " + path + "." + key);
    }
}
