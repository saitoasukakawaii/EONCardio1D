#pragma once
#include <array>
#include <bit>
#include <cstddef>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace eon::cardio1d {
struct DirectionalBaseStats {std::size_t builds=0,hits=0,invalidations=0;};
// Own the exact key and value. Caller must invalidate before any mutation
// of the native scratch backing the cached result. One context, no reentry.
template<class Command,class Value>
class DirectionalBaseCache {
    struct Record {std::vector<double> state;std::vector<Command> commands;Value value;};
    std::optional<Record> record_;
    DirectionalBaseStats stats_;
    static bool same(double a,double b)noexcept{
        using Bits=std::array<unsigned char,sizeof(double)>;
        return std::bit_cast<Bits>(a)==std::bit_cast<Bits>(b);
    }
    bool matches(std::span<const double> state,std::span<const Command> commands)const noexcept{
        if(!record_||record_->state.size()!=state.size()||record_->commands.size()!=commands.size())return false;
        for(std::size_t j=0;j<state.size();++j)if(!same(state[j],record_->state[j]))return false;
        for(std::size_t j=0;j<commands.size();++j){const auto& a=commands[j];const auto& b=record_->commands[j];
            if(a.node!=b.node||a.control!=b.control||!same(a.value,b.value)||!same(a.impedance,b.impedance))return false;
        }
        return true;
    }
public:
    void invalidate()noexcept{if(record_){record_.reset();++stats_.invalidations;}}
    DirectionalBaseStats stats()const noexcept{return stats_;}
    template<class Build>
    const Value& get(std::span<const double> state,std::span<const Command> commands,Build build){
        if(matches(state,commands)){++stats_.hits;return record_->value;}
        // Copy before mutating scratch. Failed builds never publish a valid key.
        std::vector<double> ownedState(state.begin(),state.end());
        std::vector<Command> ownedCommands(commands.begin(),commands.end());
        invalidate();
        auto value=build(std::span<const double>(ownedState),std::span<const Command>(ownedCommands));
        record_.emplace(Record{std::move(ownedState),std::move(ownedCommands),std::move(value)});
        ++stats_.builds;return record_->value;
    }
};
} // namespace eon::cardio1d
