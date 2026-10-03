#include <bits/stdc++.h>

namespace cho {
using namespace std;
using ll = long long;

vector<ll> dijkstra(int st, const vector<vector<array<int, 2>>>& g) {
	int n = g.size();
	vector<ll> dist(n, 1e18);
	using arr = array<ll, 2>;
	priority_queue<arr, vector<arr>, greater<arr>> pq;
	pq.push({0, st});
	dist[st] = 0;
	while (!pq.empty()) {
		auto [d, nw] = pq.top();
		pq.pop();
		if (dist[nw] < d) continue;
		for (auto [nx, ad] : g[nw]) {
			if (dist[nx] > dist[nw] + ad) {
				dist[nx] = dist[nw] + ad;
				pq.push({dist[nx], nx});
			}
		}
	}
	return dist;
}

}  // namespace cho