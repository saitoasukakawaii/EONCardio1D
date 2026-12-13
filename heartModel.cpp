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
//     0D heart model only left ventricle and aortic valve is considered.
//     attention the unit is CGS, not SI
//     
//----------------------------------------------------------------------


#include <heartModel.h>


Heart::Heart(const YAML::Node &config, double Period) : Tper(Period) {
    const YAML::Node &bloodMaterial = config["blood"];

    dirName = config["outputDir"].as<std::string>("results/");
    if (!dirName.empty() && dirName.back() != '/') {
        dirName += '/';
    }

    std::string heart0DModelType;
    if (config["heart0D"]) {
        const YAML::Node &heart0DConfig = config["heart0D"];
        heart0DModelType = heart0DConfig["heart0DModelType"].as<std::string>();
    }else {
        heart0DModelType = "LIANG2009";  // default
    }

    rho = bloodMaterial["rho"] ? bloodMaterial["rho"].as<double>() : 1060.;
    rho = rho/1000.0;  // SI to CGS

    // static const std::unordered_map<std::string, std::function<double(Heart*,double)>> functionMap = {
    //     {"LIANG2009", [](Heart* self, double t) { return self->elastance_lv_liang2009(t); }},
    //     {"LIANG2014", [](Heart* self, double t) { return self->elastance_lv_liang2014(t); }}
    // };

    // auto it = functionMap.find(heart0DModelType);
    // if (it != functionMap.end()) {
    //     elastance_lv = std::bind(it->second, this, std::placeholders::_1);  // 绑定 this
    // } else {
    //     throw std::runtime_error("Unknown heart0D model type: " + heart0DModelType);
    // }
    static const std::unordered_map<std::string, ElastanceFunction> functionMap = {
        {"LIANG2009", &Heart::elastance_lv_liang2009},
        {"LIANG2014", &Heart::elastance_lv_liang2014}
    };
    auto it = functionMap.find(heart0DModelType);
    if (it != functionMap.end()) {
        elastance_lv = it->second;
    } else {
        throw std::runtime_error("Unknown heart0D model type: " + heart0DModelType);
    }

    p_lv_pre = 0;
    p_lv_current = 0;
    p_lv_avg = 0;
    counter = 0;
    Tvcp = 0.3*std::sqrt(Tper);         // durations of left ventricular contraction
    Tvrp = 0.5*Tvcp;
    Tvcpvrp = Tvcp+Tvrp;
    // HR = 60/Tper, Tper = 60/HR
    tau_au = (30.2*std::exp(-60/Tper/81.2)+31.4)/1000;


    yRK4[0] = 0.0042551219;   // eta_{la-lv}
    yRK4[1] = 1.4750969642;   // Q_{la-lv}
    yRK4[2] = 133.3069607142;   // V_lv
    yRK4[3] = 0.;               // eta_{lv-aorta}
    yRK4[4] = 0.;               // Q_{aorta}

    for (int j = 0; j < numSol; ++j) {
        dydt[j] = 0.0;
        kRK4[j] = 0.0;
    }
    const double dV = yRK4[1] - yRK4[4];
    p_lv_pre = (this->*elastance_lv)(0.0) * (yRK4[2] - v_lv0) * (1.0 + Kslv*dV);
    p_lv_current = p_lv_pre;
}


Heart::~Heart(){
}

void Heart::initialOutput()
{
    std::string FileName = dirName+"heart0D.dat";
    outfile.open(FileName, std::ios::out | std::ios::trunc);
    if (outfile.is_open()) {
        outfile << std::fixed << std::setw(15) << std::setprecision(10);
    } else {
        std::cerr << "Error opening " << FileName << " for writing.\n";
        std::exit(EXIT_FAILURE);
    }
}

void Heart::solveRungeKutta(double t, double dt) {
    ++counter;
    for (int i = 0; i < rk4N; ++i) {
        dydt_heart(t + rk4c[i] * dt);
        for (int j = 0; j < numSol; ++j) {
            kRK4[j] = rk4a[i] * kRK4[j] + dt * dydt[j];
            yRK4[j] += rk4b[i] * kRK4[j];
        }
    }
    Q0 = yRK4[4];
    const double tEnd = t + dt;
    const double dV = yRK4[1] - yRK4[4];
    p_lv_current = (this->*elastance_lv)(tEnd) * (yRK4[2] - v_lv0) * (1.0 + Kslv*dV);
    p_lv_avg = (p_lv_avg*t + 0.5*dt*(p_lv_current + p_lv_pre)) / tEnd;
    p_lv_pre = p_lv_current;
}



void Heart::dydt_heart(double t){
	double p_lv, dp_la_lv, dp_lv_a;
	double Aeff_av, Aeff_va, B_va, L_va, B_av, L_av;

    double dVlvdt = yRK4[1]-yRK4[4];
	p_lv = (this->*elastance_lv)(t)*(yRK4[2]-v_lv0)*(1+Kslv*dVlvdt);
	dp_la_lv = p_la-p_lv;
	dp_lv_a = p_lv-P0;
    // dp_lv_a = p_lv-p_a;
    
    if (yRK4[0] > 1.) yRK4[0] = 1.; // eta la to lv
    if (yRK4[0] < 0.) yRK4[0] = 0.;
    if (dp_la_lv>0.) dydt[0] = (1-yRK4[0])*K_avo*dp_la_lv;
    else dydt[0] = yRK4[0]*K_avc*dp_la_lv;
    
    Aeff_av = yRK4[0]*Aeff_av_max;
    
//  flow throw la-lv valve
    if (Aeff_av < 1e-6)
    { 
        dydt[1] = 0.;
        yRK4[1] = 0.;
    }
    else 
    {
    	B_av = 0.5*rho/(Aeff_av*Aeff_av);
    	L_av = rho*l_av/Aeff_av;
      dydt[1] = (dp_la_lv-B_av*yRK4[1]*abs(yRK4[1]))/L_av; 
    }
    
    dydt[2] = yRK4[1]-yRK4[4]; // Vlv=Q_{la-lv}-Q_{lv-aorta}

//  防止越界 eta_{lv-aorta}
    if (yRK4[3] > 1.) yRK4[3] = 1.;
    if (yRK4[3] < 0.) yRK4[3] = 0.;
    if (dp_lv_a>0.) dydt[3] = (1-yRK4[3])*K_vao*dp_lv_a;
    else dydt[3] = yRK4[3]*K_vac*dp_lv_a;
    
    Aeff_va = yRK4[3]*Aeff_va_max;
    
//  flow throw lv-aorta valve
    if (Aeff_va < 1e-6)
    {
        dydt[4] = 0.;
        yRK4[4] = 0.;
    }
    else
    {
    	B_va = 0.5*rho/(Aeff_va*Aeff_va);
    	L_va = rho*l_va/Aeff_va;
        // dydt[4] = (dp_lv_a-B_va*y[4]*abs(y[4])-R_c*y[4])/L_va;
      dydt[4] = (dp_lv_a-B_va*yRK4[4]*abs(yRK4[4]))/L_va;
    }
    
	return;
}

// liang 2014
double Heart::elastance_lv_liang2014(double t)
{
    double time = std::fmod(t,Tper);
    double e;

    if (time <= Tvcp)
        e=0.5*( 1.-std::cos(M_PI*time/Tvcp) ) + std::exp(-(Tper-Tvcp)/tau_au)*cos(M_PI*time/Tvcp/2.);
    else
        e=std::exp(-(time-Tvcp)/tau_au);

    return e*EA+EB;
}

// liang 2009
double Heart::elastance_lv_liang2009(double t)
{

	double time = std::fmod(t,Tper);
	double e;

	if (time <=Tvcpvrp){
	    if (time <= Tvcp)
	        e=0.5*( 1-cos(M_PI*time/Tvcp) );
	    else
	        e=0.5*( 1+cos(M_PI*(time-Tvcp)/Tvrp) );
	        }
	else
	    e=0;

	return e*EA+EB;
}
