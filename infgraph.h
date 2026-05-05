#include "iheap.h"
#include <queue>	//priority_queue
#include <utility>  // pair
#include <numeric>
#include <algorithm>
#include <cmath>	// for ceil function
#include <limits>   // for std::numeric_limits
class InfGraph: public Graph
{
private:
	
	
public:

	


	sfmt_t sfmtSeed;


	vector<int> mis_seeds;
	vector<int> truth_seeds;

	vector<vector<int>> RR_sets_index;
	vector<vector<int>> RR_sets;  // for identifying truth seeds
	vector<vector<int>> ob_graph;
	vector<vector<int>> ob_in_plus; // E_in^+(v): in-neighbors in ob_graph with same campaign
	vector<vector<double>> ob_in_plus_prob; // corresponding edge probabilities p(u,v)
	vector<vector<int>> ob_in_minus; // E_in^-(v): in-neighbors in ob_graph with different campaign
	vector<vector<double>> ob_in_minus_prob; // corresponding edge probabilities p(u,v)
	vector<vector<int>> ob_in_all; // all incoming neighbors in G[T]
	
	// vector<int> obser_nodes;      // observed node ids
	vector<int> obser_campaign;   // 0: M, 1: T
	vector<int> obser_time;       // activation time for observed nodes
	vector<int> activated_nodes;
	int obser_t_max;              // maximum activation time in observation
	vector<vector<int>> nodes_by_time;  // nodes grouped by activation time: nodes_by_time[t] = nodes activated at time t
	vector<double> beta_v;        // β_v for each node v
	vector<double> gamma_;       // γ_v for each node v
	double mse;
	double sampleNum;
	double sample_ratio;
	double size_ratio;
	double eta_max;

    InfGraph(string folder, string graph_file): Graph(folder, graph_file)
    {
        srand(time(NULL));
        sfmt_init_gen_rand(&sfmtSeed , rand());		
		RR_sets_index.resize(n, vector<int>());
		ob_graph.resize(n, vector<int>());
		ob_in_plus.resize(n, vector<int>());
		ob_in_plus_prob.resize(n, vector<double>());
		ob_in_minus.resize(n, vector<int>());
		ob_in_minus_prob.resize(n, vector<double>());
		ob_in_all.resize(n, vector<int>());
        obser_campaign.resize(n, -1);
		obser_time.resize(n, -1);
		beta_v.resize(n, 0.0);
		gamma_.resize(n, 0.0);
		eta_max=0;
    }

    void init_hyper_graph(){
		
    }

	char* map_file(const char* fname, size_t& length)
	{
		int fd = open(fname, O_RDONLY);
		if (fd == -1)
			handle_error("open");

		// obtain file size
		struct stat sb;
		if (fstat(fd, &sb) == -1)
			handle_error("fstat");

		length = sb.st_size;

		char* addr = static_cast<char*>(mmap(NULL, length, PROT_READ, MAP_PRIVATE, fd, 0u));
		if (addr == MAP_FAILED)
			handle_error("mmap");

		// TODO close fd at some point in time, call munmap(...)
		close(fd);
		return addr;
	}

	// functions for seeds generation and reading
	void mis_seeds_read(Argument& arg){
		mis_seeds.clear();
		string file;
		file = arg.dataset + "mis_seeds_" + to_string(arg.mis_num) + "_" + to_string(arg.tru_num)+ "pm_"+to_string(arg.pm)
		+ "lamda_"+to_string(arg.Lam) + ".txt";
		ifstream inFile(file);
		if (inFile.is_open())
		{
			int number;
			while (inFile >> number)
				mis_seeds.push_back(number);
		}
    }

	void tru_seeds_read(Argument& arg){
		truth_seeds.clear();
		string file;
		file = arg.dataset + "tru_seeds_" + to_string(arg.mis_num) + "_" + to_string(arg.tru_num)+ "pm_"+to_string(arg.pm)
		+ "lamda_"+to_string(arg.Lam) + ".txt";
		ifstream inFile(file);
		if (inFile.is_open())
		{
			int number;
			while (inFile >> number)
				truth_seeds.push_back(number);
		}
    }

	void produce_mis_seeds(Argument& arg)
	{
		int total = std::min(arg.mis_num, (int)n);
		vector<int> ids;
		ids.reserve(n);
		for (unsigned int i = 0; i < n; i++) ids.push_back((int)i);
		std::stable_sort(ids.begin(), ids.end(), [this](int a, int b){
			if (deg[a] != deg[b]) return deg[a] > deg[b];
			return a < b;
		});
		string file = arg.dataset + "mis_seeds_" + to_string(arg.mis_num) + "_" + to_string(arg.tru_num)+ "pm_"+to_string(arg.pm) 
		+ "lamda_"+to_string(arg.Lam) + ".txt";
		ofstream fout(file);
		for (int i = 0; i < total; i++) {
			fout << ids[i] << endl;
			// cout << ids[i] << "\t" << deg[ids[i]] << endl;
		}
		fout.close();
	}

	//several functions for selecting truth seeds
	void gen_RRset(int sampleID)
	{
		vector<bool> is_mis_seed(n, false);
		for (int x : mis_seeds) {
			is_mis_seed[x] = true;
		}
		vector<bool> reachable(n, false);
		queue<int> q;
		for (int x : mis_seeds) {
			q.push(x);
		}
		
		while (!q.empty()) {
			int x = q.front();
			q.pop();
			for (int i = 0; i < gT[x].size(); i++) {
				int y = gT[x][i];
				if (probT[x][i] == 0) continue;
				if (probT[x][i] >= sfmt_genrand_real1(&sfmtSeed)) {
					if (!reachable[y] && !is_mis_seed[y]) {
						reachable[y] = true;
						q.push(y);
					}
				}
			}
		}
		
		vector<int> reachable_nodes;
		for (int i = 0; i < n; i++) {
			if (reachable[i] && !is_mis_seed[i]) {
				reachable_nodes.push_back(i);
			}
		}

		if (reachable_nodes.empty()) {
			return;
		}
		
		int idx = (int)(sfmt_genrand_real1(&sfmtSeed) * reachable_nodes.size());
		int source = reachable_nodes[idx];
		vector<int> rr_set;
		vector<bool> visited(n, false);
		
		
		// while (!q.empty()) q.pop();
		q.push(source);
		visited[source] = true;
		rr_set.push_back(source);

		RR_sets_index[source].push_back(sampleID);
		
		bool stop_flag = false;
		
		while (!q.empty() && !stop_flag) {
		
			int level_size = q.size();
			vector<int> current_level;
			vector<int> next_level_nodes;
			
			for (int j = 0; j < level_size; j++) {
				int x = q.front();
				q.pop();
				current_level.push_back(x);
				
				
				for (int i = 0; i < gT_reverse[x].size(); i++) {
					int y = gT_reverse[x][i];
					if (probT_reverse[x][i] == 0) continue;
					
					if (!visited[y]) {
						if (probT_reverse[x][i] >= sfmt_genrand_real1(&sfmtSeed)) {
							next_level_nodes.push_back(y);
							visited[y] = true;
						}
					}
				}
			}
			
			bool has_mis_seed = false;
			for (int y : next_level_nodes) {
				if (is_mis_seed[y]) {
					has_mis_seed = true;
					break;
				}
			}
			
	
			if (has_mis_seed) {
				stop_flag = true;
			} else {
				
				for (int y : next_level_nodes) {
					rr_set.push_back(y);
					q.push(y);
					RR_sets_index[y].push_back(sampleID);
				}
			}
		}
		
		RR_sets.push_back(rr_set);
	}

	

	void produce_truth_seeds(Argument& arg)
	{
		mis_seeds_read(arg);
		
		for(int i=0;i<10000;i++) gen_RRset(i); // tunable

		vector<int> seeds;
		vector<int> coverage(n, 0); 
		size_t maxDeg = 0;
		for (auto i = n; i--;) { 
			const auto deg = RR_sets_index[i].size();
			coverage[i] = deg;
			if (deg > maxDeg) maxDeg = deg;
		}
		vector<vector<int>> degMap(maxDeg + 1); 
		for (auto i = n; i--;) { 
			degMap[coverage[i]].push_back(i); 
		}
		vector<int> sortedNode(n); 
		vector<int> nodePosition(n); 
		vector<int> degreePosition(maxDeg + 2); 
		uint32_t idxSort = 0;
		size_t idxDegree = 0;
		for (auto& nodes : degMap) { 
			degreePosition[idxDegree + 1] = degreePosition[idxDegree] + (uint32_t)nodes.size();
			idxDegree++;
			for (auto& node : nodes) {
				nodePosition[node] = idxSort;
				sortedNode[idxSort++] = node;
			}
		}
		vector<bool> edgeMark(RR_sets.size(), false);
	
		
		int budget=arg.tru_num;
		for(int i=0;i<budget;i++){
			const auto seed = sortedNode.back(); 
			sortedNode.pop_back(); 
			int newNumV = sortedNode.size();
		
			seeds.push_back(seed); 
			// cout<<"seed: "<<seed<<" cov: "<<coverage[seed] <<endl;
			coverage[seed] = 0; 


			for (auto edgeIdx : RR_sets_index[seed]) { 
				if (RR_sets[edgeIdx].size() == 0 || edgeMark[edgeIdx]) continue; 
				edgeMark[edgeIdx] = true; 
				for (auto nodeIdx : RR_sets[edgeIdx]) { 
					if (coverage[nodeIdx] == 0) continue; 
					const auto currPos = nodePosition[nodeIdx]; 
					const auto currDeg = coverage[nodeIdx]; 
					const auto startPos = degreePosition[currDeg]; 
					const auto startNode = sortedNode[startPos]; 
					std::swap(sortedNode[currPos], sortedNode[startPos]); 
					nodePosition[nodeIdx] = startPos; 
					nodePosition[startNode] = currPos;
					degreePosition[currDeg]++; 
					coverage[nodeIdx]--; 
					
				}	
			}
			
		}

		string file = arg.dataset + "tru_seeds_" + to_string(arg.mis_num) + "_" + to_string(arg.tru_num)+ "pm_"+to_string(arg.pm) 
		+ "lamda_"+to_string(arg.Lam) + ".txt";
		ofstream fout(file);
		for(int node: seeds)
			fout << node << endl;
		fout.close();

	}
	
	// obtain a random observation as problem input
	void gen_obser(Argument& arg)
	{
		mis_seeds_read(arg);
		tru_seeds_read(arg);
		
		
		vector<int> campaign(n, -1); // -1: inactive, 0: M-active, 1: T-active
		vector<int> activate_time(n, -1);
		
		
		vector<bool> receive_M(n, false);
		vector<bool> receive_T(n, false);
		vector<int> touched; 
		queue<int> q;
		
		
		for (int x : mis_seeds) {
			campaign[x] = 0;  
			activate_time[x] = 0;
			q.push(x);
		}
		for (int x : truth_seeds) {
			campaign[x] = 1;  
			activate_time[x] = 0;
			q.push(x);
		}
		
		int current_time = 0;
		
		while (!q.empty()) {
			current_time++;
			int level_size = q.size();
			
			
			touched.clear();
		
			for (int j = 0; j < level_size; j++) {
				int u = q.front();
				q.pop();
				
				int u_campaign = campaign[u];  // 0=M, 1=T
				
				
				for (int i = 0; i < gT[u].size(); i++) {
					int v = gT[u][i];
					
					
					if (campaign[v] != -1) continue;
					
					
					if (probT[u][i] >= sfmt_genrand_real1(&sfmtSeed)) {
						if (!receive_M[v] && !receive_T[v]) touched.push_back(v);
						if (u_campaign == 0) receive_M[v] = true; else receive_T[v] = true;
					}
				}
			}
			
		
			for (int v : touched) {
				if (campaign[v] != -1) { receive_M[v] = receive_T[v] = false; continue; }
				bool has_M = receive_M[v];
				bool has_T = receive_T[v];
				int selected_campaign;
				if (has_M && !has_T) selected_campaign = 0;
				else if (!has_M && has_T) selected_campaign = 1;
				else selected_campaign = (sfmt_genrand_real1(&sfmtSeed) < arg.pm) ? 0 : 1;
				campaign[v] = selected_campaign;
				activate_time[v] = current_time;
				q.push(v);
				receive_M[v] = receive_T[v] = false; 
			}
		}
		
		// Calculate t_max
		int t_max = 0;
		for (int i = 0; i < n; i++) {
			if (activate_time[i] > t_max) {
				t_max = activate_time[i];
			}
		}
		
		// Write observation file with t_max in the first line
		string file = arg.dataset + "observation_" + to_string(arg.mis_num) + "_" + to_string(arg.tru_num)+ "pm_"+to_string(arg.pm) 
		+ "lamda_"+to_string(arg.Lam) + ".txt";
		ofstream fout(file);
		fout << t_max << endl;  // Write t_max as the first line
		for (int i = 0; i < n; i++) {
			if (campaign[i] != -1) {
				fout << i << "\t" << campaign[i] << "\t" << activate_time[i] << endl;
			}
		}
		fout.close();
	}

	void obser_graph_read(Argument& arg)
	{
		// Idempotent: clear any previously-loaded observation state.
		activated_nodes.clear();
		for (unsigned int v = 0; v < n; v++) {
			obser_campaign[v] = -1;
			obser_time[v] = -1;
			ob_graph[v].clear();
		}

		string file = arg.dataset + "observation_" + to_string(arg.mis_num) + "_" + to_string(arg.tru_num)+ "pm_"+to_string(arg.pm)
		+ "lamda_"+to_string(arg.Lam) + ".txt";
		ifstream inFile(file);
		if (inFile.is_open())
		{
			// Read t_max from the first line
			inFile >> obser_t_max;

			// Initialize nodes_by_time with size (t_max + 1)
			nodes_by_time.clear();
			nodes_by_time.resize(obser_t_max + 1);
			
			int node, campaign, time;
			while (inFile >> node >> campaign >> time)
			{
				activated_nodes.push_back(node);
				obser_campaign[node]=campaign;
				obser_time[node]=time;
				// Group nodes by activation time
				if (time >= 0 && time <= obser_t_max) {
					nodes_by_time[time].push_back(node);
				}
			}
		}
		
		for (unsigned int v = 0; v < n; v++) { 
			ob_in_plus[v].clear(); 
			ob_in_plus_prob[v].clear();
			ob_in_minus[v].clear();
			ob_in_minus_prob[v].clear();
			ob_in_all[v].clear();
		}
		for(int u: activated_nodes)
		{
			int tu = obser_time[u];
			for (int i = 0; i < (int)gT[u].size(); i++)
			{
				int v = gT[u][i];
				int tv = obser_time[v];
				if (tv != -1 && tv == tu + 1)
				{
					ob_graph[u].push_back(v);
					ob_in_all[v].push_back(u);
					// if same campaign as v, record as E_in^+(v)
					if (obser_campaign[u] == obser_campaign[v]) {
						ob_in_plus[v].push_back(u);
						ob_in_plus_prob[v].push_back(probT[u][i]);
					}
					// if different campaign from v, record as E_in^-(v)
					else {
						ob_in_minus[v].push_back(u);
						ob_in_minus_prob[v].push_back(probT[u][i]);
					}
				}
			}
		}
		
		
	}


	vector<int> edge_selection_positive(int v, vector<int>& reach)
	{
		vector<int> selected;
		const auto& in_nodes = ob_in_plus[v];
		const auto& in_probs = ob_in_plus_prob[v];
		int l = (int)in_nodes.size();
		if (l == 0) return selected;
		// compute beta_v = 1 - prod (1 - p_i)
		double prod_not = 1.0;
		for (int i = 0; i < l; i++) prod_not *= (1.0 - in_probs[i]);
		double beta = 1.0 - prod_not;
		if (beta <= 0) return selected;
		beta_v[v]=beta;
		// prefix of Pr[X_i^v]
		vector<double> prefix(l, 0.0);
		double prefix_sum = 0.0;
		double prev_prod_not = 1.0;
		for (int i = 0; i < l; i++) {
			double prXi = in_probs[i] * prev_prod_not;
			prefix_sum += prXi / beta;
			prefix[i] = prefix_sum; // cumulative normalized
			prev_prod_not *= (1.0 - in_probs[i]);
		}
		// sample first index i by r1
		double r1 = sfmt_genrand_real1(&sfmtSeed);
		int first_idx = (int)(lower_bound(prefix.begin(), prefix.end(), r1) - prefix.begin());
		if (first_idx < 0 || first_idx >= l) first_idx = l - 1;
		
		selected.push_back(first_idx);
		for (int k = first_idx + 1; k < l; k++) {
			double r2 = sfmt_genrand_real1(&sfmtSeed);
			if (r2 <= in_probs[k]) selected.push_back(k);
		}
		// check reach
		for (int idx : selected) {
			int u = in_nodes[idx];
			if (reach[u]) { reach[v] = 1; break; }
		}
		return selected;
	}


	vector<int> edge_selection_negative(Argument& arg, int v, vector<int>& reach)
	{
		vector<int> I_minus; // Line 1: I- <- empty set
		
		double p_C_plus;
		if(obser_campaign[v]==0) p_C_plus=arg.pm;
		else if(obser_campaign[v]==1) p_C_plus=arg.pt;

		const auto& in_nodes = ob_in_minus[v];
		const auto& in_probs = ob_in_minus_prob[v];
		int l_v_minus = (int)in_nodes.size();

		if (l_v_minus == 0) {
			// E_in^-(v) = ∅  ⇒  Pr[Y^v]=0, Pr[¬Y^v]=1, γ_v=1
			gamma_[v] = 1.0;
			return I_minus;
		}
		
		// Calculate Pr[Y^v] = 1 - prod(1 - p_i) and Pr[¬Y^v] = prod(1 - p_i)
		double prod_not = 1.0;
		for (int i = 0; i < l_v_minus; i++) {
			prod_not *= (1.0 - in_probs[i]);
		}
		double Pr_Y = 1.0 - prod_not; // Pr[Y^v]
		double Pr_notY = prod_not; // Pr[¬Y^v]
		
		// Calculate gamma_v = Pr[Y^v] * p_C^+ + Pr[¬Y^v]
		double gamma_v = Pr_Y * p_C_plus + Pr_notY;
		if (gamma_v <= 0) return I_minus;
		gamma_[v]=gamma_v;
		// Line 2: r1 <- random number in [0, 1]
		double r1 = sfmt_genrand_real1(&sfmtSeed);
		
		// Line 3: if r1 > Pr[Y^v] * p_C^+ / gamma_v then return I-
		double threshold = Pr_Y * p_C_plus / gamma_v;
		if (r1 > threshold) {
			return I_minus;
		}
		
		// Line 4: Find first index i via binary search
		// Calculate Pr[Y_i^v] = p_i * prod_{j=1}^{i-1} (1 - p_j)
		vector<double> prefix(l_v_minus, 0.0);
		double prefix_sum = 0.0;
		double prev_prod_not = 1.0;
		for (int i = 0; i < l_v_minus; i++) {
			double Pr_Yi = in_probs[i] * prev_prod_not;
			prefix_sum += Pr_Yi * p_C_plus / gamma_v;
			prefix[i] = prefix_sum;
			prev_prod_not *= (1.0 - in_probs[i]);
		}
		
		// Binary search for first index i
		auto it = lower_bound(prefix.begin(), prefix.end(), r1);
		int i = (int)(it - prefix.begin());
		if (i < 0 || i >= l_v_minus) i = l_v_minus - 1;
		I_minus.push_back(i);
		
		// Lines 5-7: Standard sampling for remaining edges
		for (int k = i + 1; k < l_v_minus; k++) {
			double r2 = sfmt_genrand_real1(&sfmtSeed);
			if (r2 <= in_probs[k]) {
				I_minus.push_back(k);
			}
		}
		
		// Lines 8-10: Update reachability
		if (reach[v] == 0) {
			for (int idx : I_minus) {
				int u_k = in_nodes[idx];
				if (reach[u_k] == 1) {
					reach[v] = 1;
					break;
				}
			}
		}
		
		// Line 11: return I-
		return I_minus;
	}


	map<int, double> VG_sampling(Argument& arg)
	{
		// Lines 1-4: Initialization
		// Ψ(S_M) = nodes with obser_campaign[v] == 0, Ψ(S_T) = nodes with obser_campaign[v] == 1
		
		// M_ω(v): set of seeds that can reach v (using set for efficient union)
		vector<set<int>> M_omega(n);
		// ρ_ω(v): contribution value for each node v
		vector<double> rho_omega(n, 0.0);
		// Reach_M^ω(v): reachability from M seeds
		vector<int> Reach_M(n, 0);
		// σ_ω(s): final value for each seed s in S_T
		map<int, double> sigma_omega;
		
		// Line 2: Initialize M_ω(v) = ∅, ρ_ω(S_T) = 0, Reach_M^ω(v) = 0
		// (Already done above)
		
		// Line 3: For each seed s in S_T: M_ω(s) = {s}, σ_ω(s) = 0
		for (int s : truth_seeds) {
			M_omega[s].insert(s);
			sigma_omega[s] = 0.0;
		}
		
		// Line 4: For each seed s in S_M: Reach_M^ω(s) = 1
		for (int s : mis_seeds) {
			Reach_M[s] = 1;
		}
		
		// Lines 5-18: Main iterative loop
		// Line 5: t_max = max{t(u) | u in Ψ(S_M) ∪ Ψ(S_T)}
		// t_max is already read from observation file and stored in obser_t_max
		int t_max = obser_t_max;
		
		// Line 6: for j = 1 to t_max
		for (int j = 1; j <= t_max; j++) {
			// Line 7: for each v in Ψ(S_M) ∪ Ψ(S_T) with t(v) = j
			// Use pre-grouped nodes_by_time for efficiency
			for (int v : nodes_by_time[j]) {
				// Line 8: I+ = EdgeSelection+(G[T], v, Reach_M^ω)
				vector<int> I_plus = edge_selection_positive(v, Reach_M);
				
				// Line 9: I- = EdgeSelection-(G[T], v, Reach_M^ω)
				vector<int> I_minus = edge_selection_negative(arg, v, Reach_M);
				
			
				
				// Line 11: if v in Ψ(S_T)
				if (obser_campaign[v] == 1) {
					// Line 12: ρ_ω(S_T) = Δ
					// Assuming Δ = 1.0 (you may need to adjust this based on your model)
					double Delta = arg.Del;
					rho_omega[v] = Delta;
					
					// Line 13-14: for each u_k^+ in V_in^+(v) with k in I+
					for (int idx : I_plus) {
						int u_k_plus = ob_in_plus[v][idx];
						// Merge M_ω(u_k^+) into M_ω(v) (set automatically handles duplicates)
						M_omega[v].insert(M_omega[u_k_plus].begin(), M_omega[u_k_plus].end());
					}
				}
				// Line 15: else if v in Ψ(S_M) and I- ≠ ∅
				else if (obser_campaign[v] == 0 && !I_minus.empty()) {
					// Line 16: ρ_ω(S_T) = Λ
					// Assuming Λ = 1.0 (you may need to adjust this based on your model)
					double Lambda = arg.Lam;
					rho_omega[v] = Lambda;
					
					// Line 17-18: for each u_k^- in V_in^-(v) with k in I-
					for (int idx : I_minus) {
						int u_k_minus = ob_in_minus[v][idx];
						// Merge M_ω(u_k^-) into M_ω(v) (set automatically handles duplicates)
						M_omega[v].insert(M_omega[u_k_minus].begin(), M_omega[u_k_minus].end());
					}
				}
			}
		}
		
		// Lines 19-21: Final calculation
		// Line 19: for each v in Ψ(S_M) ∪ Ψ(S_T) with Reach_M^ω(v) = 1
		for (int v : activated_nodes) {
			if(obser_time[v]==0) continue;
			if (Reach_M[v] != 1) continue;
			
			
			// Line 20: for each s in M_ω(v)
			for (int s : M_omega[v]) {
				// Line 21: σ_ω(s) += ρ_ω(S_T) / |M_ω(v)|
				if (M_omega[v].size() > 0 && rho_omega[v] > 0) {
					sigma_omega[s] += rho_omega[v] / (double)M_omega[v].size();
				}
			}
		}
		// for (int s: truth_seeds) cout<<"seed: "<<s<<"valud is : "<<sigma_omega[s]<<endl;
		// Line 22: Return {σ_ω(s) : s in S_T}
		return sigma_omega;
	}

	map<int, double> bound_compute(Argument& arg)
	{
		// M(v): seeds in S_T that can reach v
		vector<set<int>> M_set(n);
		// b_s values to return
		map<int, double> b_s;
		// Reach_M(v)
		vector<int> Reach_M(n, 0);

		// initialize: for each s in S_T → M(s) = {s}, b_s = 0
		for (int s : truth_seeds) {
			M_set[s].insert(s);
			b_s[s] = 0.0;
		}
		// for each s in S_M → Reach_M(s) = 1
		for (int s : mis_seeds) Reach_M[s] = 1;

		int t_max = obser_t_max;
		for (int j = 1; j <= t_max; j++) {
			// process nodes with t(v) = j
			for (int v : nodes_by_time[j]) {
				// for each u in V_in(v) ∩ Ψ(S_T): M(v) ← M(v) ∪ M(u)
				for (int u : ob_in_all[v]) {
					if (obser_campaign[u] == 1) {
						M_set[v].insert(M_set[u].begin(), M_set[u].end());
					}
				}
				// for each u in V_in(v): if Reach_M(u) = 1 then Reach_M(v) = 1
				for (int u : ob_in_all[v]) {
					if (Reach_M[u] == 1) { Reach_M[v] = 1; break; }
				}
			}
		}

		// accumulate bounds
		for (int v : activated_nodes) if (Reach_M[v] == 1) {
			if (obser_campaign[v] == 1) {
				for (int s : M_set[v]) b_s[s] += arg.Del;
			} else if (obser_campaign[v] == 0) {
				for (int s : M_set[v]) b_s[s] += arg.Lam;
			}
		}

		return b_s;
	}

	map<int, double> VG_App(Argument& arg)
	{
		// Step 1: bounds b_s for s in S_T
		auto b_s = bound_compute(arg);
		
		// Threshold function T(0, b, ε, δ) per formula:
		// T = (2/ε^2) * (b-0) * (1+ε) * ( (b-0)/b + ε/3 ) * ln(2/δ)
		auto threshold_T = [&](double b)->double{
			double eps = arg.epsilon;
			double delta = arg.delta;
			double diff = b;
			double frac = (b > 0 ? (diff / b) : 0.0);
			double eta = (2.0 / (eps * eps)) * diff * (1.0 + eps) * (frac + eps / 3.0) * log(2.0 / delta);
			return max(1.0, eta);
		};
		
		// Initialize accumulators Σ_s and η_s and θ_s
		map<int, double> sumSigma; // Σ_s
		map<int, double> eta;      // η_s
		map<int, int> theta_s;     // θ_s (number of samples used for s)
		for (int s : truth_seeds) {
			sumSigma[s] = 0.0;
			// double bval = b_s.count(s) ? b_s[s] : 0.0;
			eta[s] = threshold_T(b_s[s]);
			if(eta[s]>eta_max) eta_max=eta[s];
			// cout<<"eta[s]: "<<eta[s]<<endl;
			theta_s[s] = 0;
		}
		
		int theta = 0;
		auto need_more = [&](){
			for (auto &kv : eta) {
				int s = kv.first;
				if (sumSigma[s] < eta[s]) return true;
			}
			return false;
		};
		
		while (need_more()) {
			// one VG-Sampling round
			auto sigma = VG_sampling(arg); // {σ_ω(s)}
			theta += 1;
			for (auto &kv : eta) {
				int s = kv.first;
				if (sumSigma[s] < eta[s]) {
					double inc = 0.0;
					if (sigma.count(s)) inc = sigma[s];
					sumSigma[s] += inc;
					// cout<<"inc: "<<inc<<endl;
					theta_s[s] = theta;
					// if(theta_s[s]%10000==0) cout<<"seed: "<<s<<" sum: "<<sumSigma[s]<<" eta:"<< eta[s]<<endl;
				}
			}
		}
		sampleNum = theta;
		// Final estimate: \hat{σ}(s) = η_s / θ_s
		map<int, double> hat_sigma;
		for (auto &kv : eta) {
			int s = kv.first;
			int used = max(1, theta_s[s]);
			hat_sigma[s] = eta[s] / (double)used;
		}
		// for (int s: truth_seeds) cout<<"seed: "<<s<<".. the estimation is: "<<hat_sigma[s]<<"--- the sample size: "<<theta_s[s]<<endl;
			
		return hat_sigma;
		
	}
	
	//obtain ground_truth
	void gen_ground_truth(Argument& arg)
	{
		map<int, double>results = VG_App(arg);

		string file = arg.dataset + "ground_truth_" +  to_string(arg.mis_num) + "_" + to_string(arg.tru_num)+ "pm_"+to_string(arg.pm)
		+ "lamda_"+to_string(arg.Lam) + ".txt";
		ofstream fout(file);
		for(int s:truth_seeds)
		{
			fout << s << "\t" << results[s] << endl;
		}
		fout.close();
	}

	// Reposting-based proxy ground truth (paper revision).
	// Per round (Monte Carlo): every non-seed v picks ONE label uniformly at
	// random from the labels of its fired activating in-neighbors, then v's
	// full per-realization mitigation credit rho_v is attributed to that
	// single seed.
	//   - rho_v = Del for T-active v with non-empty fired I_plus; Lam for
	//     M-active v with non-empty fired I_minus (= tie-break occurred);
	//     0 otherwise. Reach_M^omega is propagated stochastically through
	//     I_plus and I_minus (same as VG_sampling).
	//   - Aggregation only counts non-seed v with Reach_M^omega(v)=1 (i.e.,
	//     v would have been M-reached in the absence of S_T).
	// Aggregate over K rounds and report the average.
	void gen_proxy_truth(Argument& arg)
	{
		const int K = 100000;
		int t_max = obser_t_max;

		set<int> seed_set;
		for (int x : mis_seeds) seed_set.insert(x);
		for (int x : truth_seeds) seed_set.insert(x);

		map<int, double> sum_contribution;
		for (int s : truth_seeds) sum_contribution[s] = 0.0;
		double sum_proxy_total = 0.0;

		for (int round = 0; round < K; round++) {
			vector<int> Reach_M(n, 0);
			for (int s : mis_seeds) Reach_M[s] = 1;

			vector<int> label(n, -1);
			for (int s : truth_seeds) label[s] = s;

			vector<double> rho(n, 0.0);

			for (int t = 1; t <= t_max; t++) {
				for (int v : nodes_by_time[t]) {
					vector<int> I_plus = edge_selection_positive(v, Reach_M);
					vector<int> I_minus = edge_selection_negative(arg, v, Reach_M);

					if (obser_campaign[v] == 1 && !I_plus.empty()) {
						rho[v] = arg.Del;
						vector<int> cand;
						for (int idx : I_plus) {
							int u = ob_in_plus[v][idx];
							if (label[u] != -1) cand.push_back(label[u]);
						}
						if (!cand.empty()) {
							int pick = (int)(sfmt_genrand_real1(&sfmtSeed) * cand.size());
							if (pick >= (int)cand.size()) pick = cand.size() - 1;
							label[v] = cand[pick];
						}
					} else if (obser_campaign[v] == 0 && !I_minus.empty()) {
						rho[v] = arg.Lam;
						vector<int> cand;
						for (int idx : I_minus) {
							int u = ob_in_minus[v][idx];
							if (label[u] != -1) cand.push_back(label[u]);
						}
						if (!cand.empty()) {
							int pick = (int)(sfmt_genrand_real1(&sfmtSeed) * cand.size());
							if (pick >= (int)cand.size()) pick = cand.size() - 1;
							label[v] = cand[pick];
						}
					}
				}
			}

			double round_total = 0.0;
			for (int v : activated_nodes) {
				if (seed_set.count(v)) continue;
				if (Reach_M[v] != 1) continue;
				if (rho[v] == 0.0) continue;
				if (label[v] == -1) continue;
				sum_contribution[label[v]] += rho[v];
				round_total += rho[v];
			}
			sum_proxy_total += round_total;
		}

		map<int, double> avg_contribution;
		for (int s : truth_seeds) avg_contribution[s] = sum_contribution[s] / (double)K;
		double avg_proxy_total = sum_proxy_total / (double)K;

		// Write directly to ground_truth_*.txt so evaluators (VG_App/MIT/SF/UNI/DEG)
		// pick up the proxy ground truth without an extra copy step. Note: this
		// overwrites any pre-existing ground_truth_*.txt (e.g., a VG-App GT
		// produced earlier by gen_ground_truth) — back it up beforehand if needed.
		string gt_file = arg.dataset + "ground_truth_" + to_string(arg.mis_num) + "_" + to_string(arg.tru_num) + "pm_" + to_string(arg.pm)
			+ "lamda_" + to_string(arg.Lam) + ".txt";
		ofstream of_gt(gt_file);
		for (int s : truth_seeds) {
			of_gt << s << "\t" << avg_contribution[s] << endl;
		}
		of_gt.close();

		sampleNum = K;
		cout << "K = " << K << ", avg_proxy_total = " << avg_proxy_total << endl;
	}



	// Compute MSE: (1/|S_T|) * sum_{s in S_T} (hat{σ}(s) - tilde{σ}(s))^2
	void compute_mse(Argument& arg, map<int, double> res)
	{
		// Read ground truth from file
		string file = arg.dataset + "ground_truth_" + to_string(arg.mis_num) + "_" + to_string(arg.tru_num)+ "pm_"+to_string(arg.pm) 
		+ "lamda_"+to_string(arg.Lam) + ".txt";
		ifstream inFile(file);
		map<int, double> ground_truth;
		
		if (inFile.is_open()) {
			int s;
			double sigma_tilde;
			while (inFile >> s >> sigma_tilde) {
				ground_truth[s] = sigma_tilde;
			}
			inFile.close();
		} else {
			cerr << "Warning: Cannot open ground truth file: " << file << endl;
			return; // Return error indicator
		}
		
		// Compute MSE
		// double mse = 0.0;
		int count = 0;
		
		for (int s : truth_seeds) {
			double hat_sigma = (res.count(s) > 0) ? res[s] : 0.0;
			double tilde_sigma = (ground_truth.count(s) > 0) ? ground_truth[s] : 0.0;
			
			double diff = hat_sigma - tilde_sigma;
			mse += diff * diff;
			count++;
		}
		
		if (count > 0) {
			mse /= (double)count;
		}
		
	}
	
	
	void compute_sample_ratio()
	{
		// Compute log10(α) = log10(1 / product) = -log10(product)
		// This avoids numerical overflow for very large values
		double log10_sum = 0.0;
		
		for (int v : activated_nodes) {
			double beta = beta_v[v];
			double gamma = gamma_[v];
			
			// Skip invalid values
			if (beta <= 0 || gamma <= 0 || !isfinite(beta) || !isfinite(gamma)) {
				continue;
			}
			
			// log10(β_v * γ_v) = log10(β_v) + log10(γ_v)
			double log10_term = log10(beta) + log10(gamma);
			if (isfinite(log10_term)) {
				log10_sum += log10_term;
			}
		}
		
		// sample_ratio stores the exponent: log10(α) = -log10_sum
	
		sample_ratio = -log10_sum;
	}

	void compute_size_ratio(Argument& arg)
	{
		// Count |Ψ(S_T)| and |Ψ(S_M)| — Ψ excludes seeds (obser_time==0)
		int count_psi_T = 0;  // non-seed nodes activated by T campaign
		int count_psi_M = 0;  // non-seed nodes activated by M campaign

		for (int v : activated_nodes) {
			if (obser_time[v] == 0) continue;
			if (obser_campaign[v] == 1) count_psi_T++;
			else if (obser_campaign[v] == 0) count_psi_M++;
		}
		
		// Compute b = |Ψ(S_T)| * Δ + |Ψ(S_M)| * Λ
		double Delta = arg.Del;
		double Lambda = arg.Lam;
		double b = count_psi_T * Delta + count_psi_M * Lambda;
		
		// Compute η = T(0, b, ε, δ)
		// η = (2/ε²) * (b-a) * (1+ε) * ((b-a)/b + ε/3) * ln(2/δ)
		double a = 0.0;
		double eps = max(1e-12, arg.epsilon);
		double delta = max(1e-12, arg.delta);
		
		double b_minus_a = b - a;
		double term1 = 2.0 / (eps * eps);
		double term2 = b_minus_a;
		double term3 = 1.0 + eps;
		double term4 = (b > 0) ? (b_minus_a / b + eps / 3.0) : (eps / 3.0);
		double term5 = log(2.0 / delta);
		
		double eta = term1 * term2 * term3 * term4 * term5;
		
		// Store result
		size_ratio = eta/eta_max;
	}
	
	map<int, double> UNI(Argument& arg)
	{
		map<int, double> avg_res = compute_overall_mitigation(arg);
		map<int, double> uni;
		double total = avg_res[-1];
		int k = (int)truth_seeds.size();
		double share = (k > 0) ? total / (double)k : 0.0;
		for (int s : truth_seeds) uni[s] = share;
		uni[-1] = total;
		return uni;
	}

	map<int, double> DEG(Argument& arg)
	{
		map<int, double> avg_res = compute_overall_mitigation(arg);
		map<int, double> deg_alloc;
		double total = avg_res[-1];
		double sum_deg = 0.0;
		for (int s : truth_seeds) sum_deg += deg[s];
		if (sum_deg <= 0) {
			double fallback = (truth_seeds.empty() ? 0.0 : total / truth_seeds.size());
			for (int s : truth_seeds) deg_alloc[s] = fallback;
		} else {
			for (int s : truth_seeds) deg_alloc[s] = total * (deg[s] / sum_deg);
		}
		deg_alloc[-1] = total;
		return deg_alloc;
	}

	map<int, double> MIT(Argument& arg)
	{
		map<int, double> avg_res = compute_overall_mitigation(arg);
		map<int, double> mit_alloc;
		double total = avg_res[-1];
		double sum_mit = 0.0;
		for (int s : truth_seeds) sum_mit += avg_res[s];
		if (sum_mit <= 0) {
			double fallback = (truth_seeds.empty() ? 0.0 : total / truth_seeds.size());
			for (int s : truth_seeds) mit_alloc[s] = fallback;
		} else {
			for (int s : truth_seeds) mit_alloc[s] = total * (avg_res[s] / sum_mit);
		}
		mit_alloc[-1] = total;
		return mit_alloc;
	}

	map<int, double> SF(Argument& arg)
	{

		vector<set<int>> M_set(n);
		vector<double> q(n, 0.0);
		for (int s : truth_seeds) M_set[s].insert(s);
		for (int s : mis_seeds) q[s] = 1.0;

		int t_max = obser_t_max;
		for (int j = 1; j <= t_max; j++) {
			for (int v : nodes_by_time[j]) {
				for (int u : ob_in_all[v]) {
					if (obser_campaign[u] == 1) {
						M_set[v].insert(M_set[u].begin(), M_set[u].end());
					}
				}
				if (obser_campaign[v] == 0) {
					q[v] = 1.0;
				} else if (obser_campaign[v] == 1) {
					double prod_not = 1.0;
					for (int k = 0; k < (int)ob_in_plus[v].size(); k++) {
						prod_not *= (1.0 - ob_in_plus_prob[v][k] * q[ob_in_plus[v][k]]);
					}
					for (int k = 0; k < (int)ob_in_minus[v].size(); k++) {
						prod_not *= (1.0 - ob_in_minus_prob[v][k] * q[ob_in_minus[v][k]]);
					}
					q[v] = 1.0 - prod_not;
				}
			}
		}

		map<int, double> res;
		for (int s : truth_seeds) res[s] = 0.0;

		for (int v : activated_nodes) {
			if (obser_time[v] == 0) continue;
			if (q[v] <= 0) continue;
			if (M_set[v].empty()) continue;

			double credit;
			if (obser_campaign[v] == 1) {
				credit = arg.Del * q[v];
			} else if (obser_campaign[v] == 0) {
				double prod_not = 1.0;
				for (double p : ob_in_minus_prob[v]) prod_not *= (1.0 - p);
				double Pr_Y = 1.0 - prod_not;
				double denom = arg.pm * Pr_Y + prod_not;
				if (denom <= 0) continue;
				double posterior = arg.pm * Pr_Y / denom;
				credit = arg.Lam * posterior;
			} else continue;

			if (credit <= 0) continue;
			double share = credit / (double)M_set[v].size();
			for (int s : M_set[v]) res[s] += share;
		}

		return res;
	}

	
	map<int, double> compute_overall_mitigation(Argument& arg)
	{
		// Monte Carlo average over multiple runs
		const int cnt = 10000;
		map<int, double> acc;
		// initialize accumulator for all interested keys (truth seeds and -1 for sum)
		for (int s : truth_seeds) acc[s] = 0.0;
		acc[-1] = 0.0;
		
		for (int i = 0; i < cnt; i++) {
			auto res = VG_mitigation(arg);
			// accumulate
			acc[-1] += res[-1];
			for (int s : truth_seeds) acc[s] += res[s];
		}
		
		// average
		for (int s : truth_seeds) acc[s] /= (double)cnt;
		acc[-1] /= (double)cnt;
		
		// optional: print
		// cout << "avg_sum: " << acc[-1] << endl;
		// for (int s : truth_seeds) cout << "avg_res[" << s << "]: " << acc[s] << endl;
		
		return acc;
	}

	
	map<int, double> VG_mitigation(Argument& arg)
	{
		vector<set<int>> M_omega(n);
			vector<double> rho_omega(n, 0.0);
			vector<int> Reach_M(n, 0);
			map<int, double> res;
			
			for (int s : truth_seeds) {
				M_omega[s].insert(s);
				res[s] = 0.0;
			}
			res[-1]=0.0;
			for (int s : mis_seeds) {
				Reach_M[s] = 1;
			}
			int t_max = obser_t_max;
			for (int j = 1; j <= t_max; j++) {
			
				for (int v : nodes_by_time[j]) {					
					vector<int> I_plus = edge_selection_positive(v, Reach_M);
					
					vector<int> I_minus = edge_selection_negative(arg, v, Reach_M);
					// if (Reach_M[v] == 0) continue;
					if (obser_campaign[v] == 1) {
						double Delta = arg.Del;
						rho_omega[v] = Delta;
						for (int idx : I_plus) {
							int u_k_plus = ob_in_plus[v][idx];
							
							M_omega[v].insert(M_omega[u_k_plus].begin(), M_omega[u_k_plus].end());
						}
						
					}
					else if (obser_campaign[v] == 0 && !I_minus.empty()) {
						double Lambda = arg.Lam;
						rho_omega[v] = Lambda;
						for (int idx : I_minus) {
							int u_k_minus = ob_in_minus[v][idx];
							M_omega[v].insert(M_omega[u_k_minus].begin(), M_omega[u_k_minus].end());
						}
						
					}
					// if (Reach_M[v] == 0) rho_omega[v] = 0;
				}
			}
			
			double sum_mitigation=0;
			for (int v : activated_nodes) {
				if(obser_time[v]==0) continue;
				if (Reach_M[v] != 1) continue;
				
				sum_mitigation+=rho_omega[v];
				
				for (int s : M_omega[v]) {
					if (M_omega[v].size() > 0 && rho_omega[v] > 0) {
						res[s] += rho_omega[v];
					}
				}
			}
			res[-1]=sum_mitigation;
			return res;
	}
	

	

	
	

	

};