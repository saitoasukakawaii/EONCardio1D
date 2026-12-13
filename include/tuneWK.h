#pragma once

#include "ArteryNode.h"
#include <filesystem>

class VesselPlan;

void tuneWK(const YAML::Node& config, Artery* artery[], std::vector<NetNode>& nodes,
            const TimeInfo& timeInfo, VesselPlan& plan,
            const std::filesystem::path& directory = ".");

// Keep the original entry point for callers that do not already own a plan.
void tuneWK(const YAML::Node& config, Artery* artery[], std::vector<NetNode>& nodes,
            TimeInfo& timeInfo);
