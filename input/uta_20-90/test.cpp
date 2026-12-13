#include <iostream>
#include <random>
#include <iomanip>

using namespace std;

int main() {
    double time = 0.0;       // 初始时间
    double period = 1.0;     // 周期长度
    double maxTime = 10.0;   // 总时间
    bool enteredCycle = false; // 标记是否第一次进入某个周期
    
    // 使用正态分布模拟时间步长的波动，均值为1e-4，标准差可以调整
    random_device rd;
    mt19937 gen(rd());
    normal_distribution<> dist(1e-4, 1e-6); // 均值1e-4，标准差1e-6
    
    cout << "Time steps with small random fluctuations:" << endl;
    int currentCycle = 0;

    // 模拟递增时间
    while (time < maxTime) {
        double dt = dist(gen);  // 从正态分布中获取随机波动的时间步长
        time += dt;             // 增加时间，考虑随机波动
        
        double cycleStart = currentCycle * period;           // 当前周期的开始时间
	if (enteredCycle && (time >= cycleStart && time < cycleStart + period)) {
            enteredCycle = false;  // 标记为已经进入
        }
        
        // 判断第一次进入某个周期
        if (!enteredCycle && (time >= cycleStart && time < cycleStart + period)) {
            cout << "First time entering cycle starting at time: " << cycleStart << endl;
	    cout << "dt: " << dt;
            enteredCycle = true;  // 标记为已经进入
	    currentCycle++;
        }

        // 输出当前时间和当前周期
        // cout << fixed << setprecision(6) << "Time: " << time << ", In cycle starting at " << cycleStart << endl;
    }

    return 0;
}

