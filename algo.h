#pragma once
#pragma once
#include <chrono>
#include <ctime>
#include <ratio>
#include <queue>
#include <ctime>
//#include "infgraph.h"
#define e exp(1)
#define c 2*(exp(1)-2)

using namespace std::chrono;

class Math {
public:
	static double log2(int n) {
		return log(n) / log(2);
	}
	static double logcnk(int n, int k) {
		double ans = 0;
		for (int i = n - k + 1; i <= n; i++)
		{
			ans += log(i);
		}
		for (int i = 1; i <= k; i++)
		{
			ans -= log(i);
		}
		return ans;
	}
};

class algo
{
private:


public:
	

	static void main(InfGraph& g, Argument& arg)
	{

		sfmt_t sfmtSeed;
		sfmt_init_gen_rand(&sfmtSeed, rand());

		ofstream of(arg.res, ios::app);
		g.init_hyper_graph();

		if(arg.algo=="initialize")
		{
			g.produce_mis_seeds(arg);
			g.produce_truth_seeds(arg);
			g.gen_obser(arg);
		}
		

		g.mis_seeds_read(arg);
		g.tru_seeds_read(arg);
		g.obser_graph_read(arg);

		map<int, double> res;
		high_resolution_clock::time_point startTime = high_resolution_clock::now();
		
		if(arg.algo=="gen_ground_truth")
		{
			g.gen_ground_truth(arg);
		}
		else if(arg.algo=="gen_proxy_truth")
		{
			g.gen_proxy_truth(arg);
		}
		else if(arg.algo=="VG_App")
		{
			res = g.VG_App(arg);
		}
		else if(arg.algo=="UNI")
		{
			res = g.UNI(arg);
		}
		else if(arg.algo=="DEG")
		{
			res = g.DEG(arg);
		}
		else if(arg.algo=="MIT")
		{
			res = g.MIT(arg);
		}
		else if(arg.algo=="SF")
		{
			res = g.SF(arg);
		}

		

		high_resolution_clock::time_point endTime = high_resolution_clock::now();
		duration<double> interval = duration_cast<duration<double>>(endTime - startTime);
		cout << "time:" << interval.count() << endl;

		g.compute_mse(arg, res);
		cout << "MSE: " << g.mse <<  endl;
		g.compute_sample_ratio();
		cout << "efficiency_metric: 10^" << g.sample_ratio <<  endl; // 10^{.}
		cout<<"sample num: "<<g.sampleNum<<endl;

		g.compute_size_ratio(arg);
		cout<<"size_ratio: "<<g.size_ratio<<endl;
		of << g.mse << "\t" << (double)interval.count() << "\t" << g.sample_ratio << "\t" << g.size_ratio << "\t" << g.sampleNum << endl;
		

		of.close();
	}
};
