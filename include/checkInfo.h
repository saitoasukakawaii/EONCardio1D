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
//     Check informations of arteries and nodes.
//     
//----------------------------------------------------------------------

#pragma once
#include <string>
#include <fstream>
#include <iostream>
#include <vector>
#include <yaml-cpp/yaml.h>
#include <ArteryNode.h>
#include <tools.h>

bool checkInputFile(){


    return false;
}

bool checkVessels(const YAML::Node &config, const std::vector<NetNode> &NetNodeLists,
                  const std::string& vesselName = "vesselInfo.log") {
    // bool flags = true;
    const YAML::Node &network = config["network"];
    std::cout << "\n******************************************\n"
            << "create vessel info to: " 
            << vesselName
            << "......\n";

    std::ofstream vesselFile(vesselName, std::ios::out | std::ios::trunc);

    if(vesselFile.is_open()){
        if(config["project_name"]){
            vesselFile << "The project name is: '" << config["project_name"].as<std::string>() << "'.\n\n";
        }else{
            vesselFile << "There is no project name, use project name: 'default'.\n\n";
        }
      
        // the number of artery segment
        int lenNetWork = network.size();
        vesselFile << "There is/are " << lenNetWork << " artery/arteries.\n\n";

        vesselFile << "There are " << NetNodeLists.size() << " nodes.\n\n";

        #ifdef USE_TRANSPORT
        vesselFile << "\nTransport equation is on!\n";
        #endif

        int InletNodeNum=0, OutletNodeNum=0;
        int BifNodeSize=0, ConjunctionNodeNum=0;
        int TrifNodeSize=0, MergeNodeNum=0, confluences=0;
        for(size_t i=0;i<NetNodeLists.size();++i){
            if(NetNodeLists[i].nodeType==NodeBase::CONFLUENCE) ++confluences;
            if(NetNodeLists[i].nodeType==NodeBase::INLET) InletNodeNum++;
            if(NetNodeLists[i].nodeType==NodeBase::OUTLET) OutletNodeNum++;
            if(NetNodeLists[i].nodeType==NodeBase::BIFURCATIONS) BifNodeSize++;
            if(NetNodeLists[i].nodeType==NodeBase::ANASTOMOSIS) MergeNodeNum++;
            if(NetNodeLists[i].nodeType==NodeBase::TRIFURCATIONS) TrifNodeSize++;
            if(NetNodeLists[i].nodeType==NodeBase::CONJUNCTIONS) ConjunctionNodeNum++;
        }
        vesselFile << "Inlet node number: " << InletNodeNum << "\n";
        vesselFile << "Outlet node number: " << OutletNodeNum << "\n";
        vesselFile << "Bifurcation node number: " << BifNodeSize << "\n";
        if(confluences) vesselFile << "Four-vessel confluences: " << confluences << "\n";
        vesselFile << "Merge node number: " << MergeNodeNum << "\n";
        vesselFile << "Conjunction node number: " << ConjunctionNodeNum << "\n";
        vesselFile << "Trifurcation node number: " << TrifNodeSize << "\n\n";

    //     for(size_t i=0;i<NetNodeLists.size();++i)
    // {
    //     if(NetNodeLists[i].nodeType==NodeBase::DEFAULT)
    //         std::cout << "default node, maybe some wrong while writing config file." << std::endl;
    //     if(NetNodeLists[i].nodeType==NodeBase::INLET)
    //         std::cout << "inlet node " << i+1 << ", with inlet artery: " << NetNodeLists[i].daughterArteries << std::endl;
    //     if(NetNodeLists[i].nodeType==NodeBase::OUTLET)
    //         std::cout << "outlet node " << i+1 << ", with outlet artery: " << NetNodeLists[i].fatherArteries << std::endl;
    //     if(NetNodeLists[i].nodeType==NodeBase::BIFURCATIONS)
    //         std::cout << "bifurcation node " << i+1 << ", with father arteries: " << NetNodeLists[i].fatherArteries << ", and daughter arteries: " << NetNodeLists[i].daughterArteries << std::endl;
    //     if(NetNodeLists[i].nodeType==NodeBase::ANASTOMOSIS)
    //         std::cout << "anastomosis node " << i+1 << ", with father arteries: " << NetNodeLists[i].fatherArteries << ", and daughter arteries: " << NetNodeLists[i].daughterArteries << std::endl;
    //     if(NetNodeLists[i].nodeType==NodeBase::TRIFURCATIONS)
    //         std::cout << "trifurcation node " << i+1 << ", with father arteries: " << NetNodeLists[i].fatherArteries << ", and daughter arteries: " << NetNodeLists[i].daughterArteries << std::endl;
    //     if(NetNodeLists[i].nodeType==NodeBase::CONJUNCTIONS)
    //         std::cout << "conjunction node " << i+1 << ", with father arteries: " << NetNodeLists[i].fatherArteries << ", and daughter arteries: " << NetNodeLists[i].daughterArteries << std::endl;
    // }
        for(size_t i=0;i<NetNodeLists.size();++i)
        {

            if(NetNodeLists[i].nodeType==NodeBase::INLET)
            {
                int ArteryIndex = NetNodeLists[i].daughterArteries[0];
                vesselFile << "The inlet of Artery " << network[ArteryIndex]["label"] << "\n";
            }

            if(NetNodeLists[i].nodeType==NodeBase::OUTLET)
            {
                int ArteryIndex = NetNodeLists[i].fatherArteries[0];
                if ( !network[ArteryIndex]["outletType"] )
                {
                    vesselFile << "There is not outlet type for Artery " << network[ArteryIndex]["label"] << "\n";
                    vesselFile.close();
                    return false;
                }else
                {
                    vesselFile << "The outletType of Artery " << network[ArteryIndex]["label"] << " is : "
                    << network[ArteryIndex]["outletType"] << "\n"   ;
                }
            }
            if ( NetNodeLists[i].nodeType==NodeBase::OUTLET || NetNodeLists[i].nodeType==NodeBase::INLET ){
                switch (NetNodeLists[i].boundaryType)
                {
                case NodeBase::HEART:
                    {
                        vesselFile << "heart0D boundary" << "\n\n";
                        break;
                    }
                case NodeBase::FLOW:
                    {
                        vesselFile << "flow boundary" << "\n\n";
                        break;
                    }
                case NodeBase::PRESSURE:
                    {
                        vesselFile << "pressure boundary" << "\n\n";
                        break;
                    }
                case NodeBase::AREA:
                    {
                        vesselFile << "area boundary" << "\n\n";
                        break;
                    }
                case NodeBase::VELOCITY:
                    {
                        vesselFile << "velocity boundary" << "\n\n";
                        break;
                    }
                case NodeBase::WINDKESSEL:
                    {
                        vesselFile << "windkessel boundary" << "\n\n";
                        break;
                    }
                case NodeBase::COUPLED:
                    {
                        vesselFile << "microcirculation boundary" << "\n\n";
                        break;
                    }
                case NodeBase::STRUCTURETREE:
                    {
                        vesselFile << "structure tree boundary" << "\n\n";
                        break;
                    }
                case NodeBase::REFLECTION:
                    {
                        vesselFile << "reflection boundary" << "\n\n";
                        break;
                    }
                case NodeBase::RESISTANCE:
                    {
                        vesselFile << "resistance boundary" << "\n\n";
                        break;
                    }
                
                    
                default:
                    {
                        vesselFile << "boundary type must be specified!\n"
                                    << "e.g.'outletType: Q|A|u|P|heart|wk3|st|resistance|reflection'";
                        vesselFile.close();
                        return false;
                        break;
                    }
                }// end switch case
            }// end if
        }// end for loop
        for (size_t i=0;i<NetNodeLists.size();++i)
        {
            vesselFile << "--------------------------------------- ";
            vesselFile << "current node is " << i+1 << "\n";
    
            vesselFile << "current node's daughter size: " << NetNodeLists[i].getDaughterArteriesSize() << "\n";
            vesselFile << "current node's daughter: "; 
            for(size_t j=0;j<NetNodeLists[i].getDaughterArteriesSize();++j){
                vesselFile << NetNodeLists[i].daughterArteries[j]+1 << " ";
            }
            vesselFile << "\n";
            vesselFile << "current node's daughter artery name: "; 
            for(size_t j=0;j<NetNodeLists[i].getDaughterArteriesSize();++j){
                vesselFile  << "'"
                            << network[NetNodeLists[i].daughterArteries[j]]["label"].as<std::string>() 
                            << "' ";
            }
            vesselFile << "\n";          
            vesselFile << "current node's father size: " << NetNodeLists[i].getFatherArteriesSize() << "\n";
            vesselFile << "current node's father: ";
            for(size_t j=0;j<NetNodeLists[i].getFatherArteriesSize();++j){
                vesselFile << NetNodeLists[i].fatherArteries[j]+1 << " ";
            }
            vesselFile << "\n";
            vesselFile << "current node's father artery name: "; 
            for(size_t j=0;j<NetNodeLists[i].getFatherArteriesSize();++j){
                vesselFile << "'"
                           << network[NetNodeLists[i].fatherArteries[j]]["label"].as<std::string>() 
                           << "' ";
            }
            vesselFile << "\n";
            if(NetNodeLists[i].nodeType==NodeBase::CONJUNCTIONS)
            {
               if( NetNodeLists[i].boundaryType==NodeBase::STENOSIS )
                    {
                        vesselFile << "stenosis node" << "\n";
                        break;
                    }
            }
            vesselFile << "\n";
        }

    }else{
        std::cerr << "Error opening " << vesselName << " for writing.\n";
        return false;
    }
    vesselFile.close();
    return bool(vesselFile);
}
