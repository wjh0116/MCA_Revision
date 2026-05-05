#define HEAD_INFO

#include "sfmt/SFMT.h"
#include "head.h"

class Argument {
public:
    string dataset;
    string res;
    string algo;
    int mis_num;
    int tru_num;
    double pm;
    double pt;
    
    double Del;
    double Lam;

    double epsilon;
    double delta;
    

};

#include "graph.h"
#include "infgraph.h"
#include "algo.h"



void run_with_parameter(InfGraph& g,  Argument& arg)
{
    algo::main(g, arg);

    //OutputSeedSetToFile(g.seedSet, arg);
}
void Run(int argn, char** argv)
{
    Argument arg;


    for (int i = 0; i < argn; i++)
    {
       
        if (argv[i] == string("-dataset"))
            arg.dataset = argv[i + 1];
        if (argv[i] == string("-algo"))
            arg.algo = argv[i + 1];

        if (argv[i] == string("-misNum"))
            arg.mis_num = atoi(argv[i + 1]);
        if (argv[i] == string("-truNum"))
            arg.tru_num = atoi(argv[i + 1]);
        if (argv[i] == string("-pm"))
            arg.pm = stod(argv[i + 1]);
        if (argv[i] == string("-Del"))
            arg.Del = stod(argv[i + 1]);
        if (argv[i] == string("-Lam"))
            arg.Lam = stod(argv[i + 1]);

        if (argv[i] == string("-epsilon"))
            arg.epsilon = stod(argv[i + 1]);
        if (argv[i] == string("-delta"))
            arg.delta = stod(argv[i + 1]);

    }
    ASSERT(arg.dataset != "");
    string temp_name = arg.dataset.substr(arg.dataset.find_last_of("/") + 1);
    arg.pt= 1 - arg.pm;
    arg.res = "results/res_" + temp_name  + "_algo=" + arg.algo + "_seedsNUm=" + to_string(arg.mis_num) + "_" + to_string(arg.tru_num) + "_pm="+to_string(arg.pm) + "_lamda="+to_string(arg.Lam);
    arg.dataset = arg.dataset + "/";
    string graph_file;
    graph_file = arg.dataset + "graph_ic.inf";
    InfGraph g(arg.dataset, graph_file);
    run_with_parameter(g, arg);
}


int main(int argn, char** argv)
{
    __head_version = "v1";
    OutputInfo info(argn, argv);

    Run(argn, argv);
}

