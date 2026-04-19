#include <iostream>
#include <vector>
#include <set>
#include <tuple>
#include <algorithm>
#include <chrono>
#include <functional>
#include <cmath>
#include <mutex>
#include <thread>
#include <atomic>
using namespace std;
using namespace chrono;

struct TetCoord {
    int a, b, c, d;
    
    TetCoord(int a_, int b_, int c_, int d_) {
        int sum = a_ + b_ + c_ + d_;
        a = a_;
        b = b_;
        c = c_;
        d = d_ - sum;
    }
    
    void print() const {
        cout << "(" << a << "," << b << "," << c << "," << d << ")";
    }
    
    void toCartesian(double& x, double& y, double& z) const {
        x = -a + b + c - d;
        y = -a + b - c + d;
        z = -a - b + c + d;
        x /= 2.0;
        y /= 2.0;
        z /= 2.0;
    }
    
    bool equals(const TetCoord& other) const {
        return a == other.a && b == other.b && c == other.c && d == other.d;
    }
    
    int squaredNorm() const {
        return a*a + b*b + c*c + d*d;
    }
};

int dist(const TetCoord& p1, const TetCoord& p2) {
    int da = p1.a - p2.a;
    int db = p1.b - p2.b;
    int dc = p1.c - p2.c;
    int dd = p1.d - p2.d;
    return da*da + db*db + dc*dc + dd*dd;
}

// 生成所有點，只包含到原點距離平方 ≤ maxDist 的點
vector<TetCoord> generatePointsInRange(int maxDist) {
    vector<TetCoord> points;
    set<tuple<int,int,int,int>> seen;
    
    int maxCoord = (int)sqrt(maxDist);
    
    for (int a = -maxCoord; a <= maxCoord; a++) {
        for (int b = -maxCoord; b <= maxCoord; b++) {
            for (int c = -maxCoord; c <= maxCoord; c++) {
                int d = -a - b - c;
                if (abs(d) > maxCoord) continue;
                
                TetCoord p(a, b, c, d);
                
                if (p.squaredNorm() > maxDist) continue;
                
                tuple<int,int,int,int> key = {a, b, c, d};
                if (seen.find(key) == seen.end()) {
                    seen.insert(key);
                    points.push_back(p);
                }
            }
        }
    }
    
    return points;
}

// ========== 分支界限法找最大 clique ==========
class MaxCliqueFinder {
private:
    vector<vector<bool>> adj;
    vector<int> bestClique;
    int n;
    
    // 貪婪著色求上界
    int greedyColoring(const vector<int>& candidates, vector<int>& color) {
        int maxColor = 0;
        color.assign(candidates.size(), -1);
        
        for (size_t i = 0; i < candidates.size(); i++) {
            vector<bool> used(candidates.size(), false);
            for (size_t j = 0; j < i; j++) {
                if (adj[candidates[i]][candidates[j]]) {
                    used[color[j]] = true;
                }
            }
            int c = 0;
            while (used[c]) c++;
            color[i] = c;
            if (c > maxColor) maxColor = c;
        }
        return maxColor + 1;
    }
    
    void branchAndBound(vector<int>& currentClique, vector<int>& candidates) {
        // 更新最佳解
        if (currentClique.size() > bestClique.size()) {
            bestClique = currentClique;
        }
        
        // 上界估計
        vector<int> color;
        int upperBound = greedyColoring(candidates, color);
        if (currentClique.size() + upperBound <= bestClique.size()) {
            return;
        }
        
        // 按顏色排序（顏色大的優先）
        vector<pair<int, int>> coloredCandidates;
        for (size_t i = 0; i < candidates.size(); i++) {
            coloredCandidates.push_back({color[i], candidates[i]});
        }
        sort(coloredCandidates.begin(), coloredCandidates.end(),
             [](const pair<int,int>& a, const pair<int,int>& b) {
                 return a.first > b.first;
             });
        
        for (size_t i = 0; i < coloredCandidates.size(); i++) {
            int v = coloredCandidates[i].second;
            
            // 剪枝
            if (currentClique.size() + coloredCandidates[i].first + 1 <= bestClique.size()) {
                break;
            }
            
            // 建立新的候選點集合
            vector<int> newCandidates;
            for (size_t j = i + 1; j < coloredCandidates.size(); j++) {
                int u = coloredCandidates[j].second;
                if (adj[v][u]) {
                    newCandidates.push_back(u);
                }
            }
            
            currentClique.push_back(v);
            branchAndBound(currentClique, newCandidates);
            currentClique.pop_back();
        }
    }
    
public:
    MaxCliqueFinder(const vector<vector<bool>>& adjacency) : adj(adjacency), n(adjacency.size()) {}
    
    vector<int> findMaxClique() {
        bestClique.clear();
        vector<int> currentClique;
        vector<int> candidates;
        for (int i = 0; i < n; i++) {
            candidates.push_back(i);
        }
        
        // 按度數排序（大的優先）
        sort(candidates.begin(), candidates.end(), [&](int a, int b) {
            int degA = 0, degB = 0;
            for (int i = 0; i < n; i++) {
                if (adj[a][i]) degA++;
                if (adj[b][i]) degB++;
            }
            return degA > degB;
        });
        
        branchAndBound(currentClique, candidates);
        return bestClique;
    }
};

int main() {
    // ========== 步驟1：定義 13 個錨點（平移後的新點） ==========
    vector<TetCoord> anchors = {
        TetCoord(-1, 0, 0, 1),   // 1
        TetCoord(-1, 0, 1, 0),   // 2
        TetCoord(0, -1, 0, 1),   // 3
        TetCoord(-1, 1, 0, 0),   // 4
        TetCoord(0, -1, 1, 0),   // 5
        TetCoord(0, 0, -1, 1),   // 6
        TetCoord(0, 0, 0, 0),    // 7 (原點)
        TetCoord(0, 0, 1, -1),   // 8
        TetCoord(0, 1, -1, 0),   // 9
        TetCoord(0, 1, 0, -1),   // 10
        TetCoord(1, -1, 0, 0),   // 11
        TetCoord(1, 0, -1, 0),   // 12
        TetCoord(1, 0, 0, -1)    // 13
    };
    
    // ========== 使用者設定 ==========
    int maxDistanceValue;
    int totalDistanceTypes;
    
    cout << "=== 參數設定 ===" << endl;
    cout << "請輸入距離的最大值 (例如 20): ";
    cin >> maxDistanceValue;
    cout << "請輸入總距離種類數 (不含 0): ";
    cin >> totalDistanceTypes;
    totalDistanceTypes += 1;
    
    // 固定包含 0,2,4,6,8
    vector<int> coreDistances = {2, 4, 6, 8};
    int coreCount = 5; // 0 + 2,4,6,8
    
    int extraNeeded = totalDistanceTypes - coreCount;
    
    if (extraNeeded < 0) {
        cout << "警告：totalDistanceTypes 小於 5，將只使用前 " << totalDistanceTypes << " 種距離" << endl;
        extraNeeded = 0;
    }
    
    // 生成所有點
    vector<TetCoord> allPoints = generatePointsInRange(maxDistanceValue);
    cout << "\n到原點距離 ≤ " << maxDistanceValue << " 的點共有 " << allPoints.size() << " 個" << endl;
    
    // 生成所有可能的距離值
    set<int> distanceSet;
    TetCoord origin(0,0,0,0);
    
    for (const auto& p : allPoints) {
        int d = dist(origin, p);
        if (d > 0 && d <= maxDistanceValue) {
            distanceSet.insert(d);
        }
    }
    
    for (size_t i = 0; i < allPoints.size(); i++) {
        for (size_t j = i + 1; j < allPoints.size(); j++) {
            int d = dist(allPoints[i], allPoints[j]);
            if (d > 0 && d <= maxDistanceValue) {
                distanceSet.insert(d);
            }
        }
    }
    
    vector<int> allDistances(distanceSet.begin(), distanceSet.end());
    sort(allDistances.begin(), allDistances.end());
    
    cout << "距離 ≤ " << maxDistanceValue << " 的所有可能距離值（不含 0）: ";
    for (int d : allDistances) {
        cout << d << " ";
    }
    cout << endl;
    cout << "共有 " << allDistances.size() << " 種距離" << endl;
    
    // 確保核心距離都在列表中
    for (int core : coreDistances) {
        bool found = false;
        for (int d : allDistances) {
            if (d == core) { found = true; break; }
        }
        if (!found) {
            cout << "錯誤：" << core << " 不在距離列表中！" << endl;
            return 1;
        }
    }
    
    // 候選距離：排除核心距離
    vector<int> candidatesForSelection;
    for (int d : allDistances) {
        bool isCore = false;
        for (int core : coreDistances) {
            if (d == core) { isCore = true; break; }
        }
        if (!isCore) candidatesForSelection.push_back(d);
    }
    
    if (extraNeeded > (int)candidatesForSelection.size()) {
        cout << "錯誤：需要選 " << extraNeeded << " 個額外距離，但只有 " 
             << candidatesForSelection.size() << " 個候選距離可用" << endl;
        return 1;
    }
    
    // 計算總組合數
    long long totalComb = 1;
    for (int i = 0; i < extraNeeded; i++) totalComb *= (candidatesForSelection.size() - i);
    for (int i = 1; i <= extraNeeded; i++) totalComb /= i;
    
    cout << "\n需要測試的 distance set 數量: " << totalComb << endl;
    cout << "固定距離: {0, 2, 4, 6, 8}" << endl;
    if (extraNeeded > 0) {
        cout << "需要額外選取 " << extraNeeded << " 個距離" << endl;
    }
    cout << "正在計算中...（每 10 秒輸出一次進度）" << endl;
    cout << "提示：如果結果異常，請嘗試用 -O0 編譯： clang++ -std=c++17 -O0 main.cpp -o program" << endl;
    
    auto startTime = high_resolution_clock::now();
    
    // 儲存最佳結果
    int bestCliqueSize = 0;
    vector<int> bestDistanceSet;
    vector<TetCoord> bestPoints;
    atomic<int> testedCount{0};
    atomic<bool> finished{false};
    
    vector<int> currentIndices;
    mutex resultMutex;
    
    // 進度輸出執行緒（detach 方式）
    thread progressThread([&]() {
        while (!finished.load()) {
            this_thread::sleep_for(chrono::seconds(10));
            if (!finished.load()) {
                int current = testedCount.load();
                auto now = high_resolution_clock::now();
                auto elapsed = duration_cast<seconds>(now - startTime).count();
                cout << "[進度] 已執行 " << elapsed << " 秒，已完成 " << current 
                     << " / " << totalComb << " 個 distance set ("
                     << (current * 100.0 / totalComb) << "%)" << endl;
            }
        }
    });
    progressThread.detach();
    
    // 遞迴生成組合
    function<void(int, int)> generateCombinations = [&](int start, int depth) {
        if (depth == extraNeeded) {
            testedCount++;
            
            // 建構 distance set：固定包含 0,2,4,6,8
            set<int> distSet;
            distSet.insert(0);
            for (int core : coreDistances) {
                distSet.insert(core);
            }
            for (int idx : currentIndices) {
                distSet.insert(candidatesForSelection[idx]);
            }
            
            // ========== 步驟2：選出距離所有錨點都在 distSet 內的點 ==========
            vector<TetCoord> selectedPoints;
            
            for (const auto& p : allPoints) {
                bool valid = true;
                for (const auto& anchor : anchors) {
                    int d = dist(p, anchor);
                    if (!distSet.count(d)) {
                        valid = false;
                        break;
                    }
                }
                if (valid) {
                    selectedPoints.push_back(p);
                }
            }
            
            if (selectedPoints.size() < 2) {
                return;
            }
            
            // ========== 步驟3：連邊並找最大完全子圖 ==========
            int n = selectedPoints.size();
            vector<vector<bool>> adj(n, vector<bool>(n, false));
            
            for (int i = 0; i < n; i++) {
                adj[i][i] = true;
                for (int j = i + 1; j < n; j++) {
                    int d = dist(selectedPoints[i], selectedPoints[j]);
                    if (distSet.count(d)) {
                        adj[i][j] = adj[j][i] = true;
                    }
                }
            }
            
            // 找最大 clique（分支界限法）
            MaxCliqueFinder finder(adj);
            vector<int> maxClique = finder.findMaxClique();
            
            if ((int)maxClique.size() > bestCliqueSize) {
                lock_guard<mutex> lock(resultMutex);
                bestCliqueSize = maxClique.size();
                bestDistanceSet.clear();
                for (int d : distSet) bestDistanceSet.push_back(d);
                bestPoints.clear();
                for (int idx : maxClique) {
                    bestPoints.push_back(selectedPoints[idx]);
                }
                cout << "\n[新紀錄] distance set { ";
                for (int d : distSet) cout << d << " ";
                cout << "} 產生 clique 大小 = " << bestCliqueSize 
                     << " (selectedPoints 總數 = " << selectedPoints.size() << ")" << endl;
            }
            
            return;
        }
        
        for (int i = start; i < (int)candidatesForSelection.size(); i++) {
            currentIndices.push_back(i);
            generateCombinations(i + 1, depth + 1);
            currentIndices.pop_back();
        }
    };
    
    if (extraNeeded == 0) {
        // 直接測試固定集合
        set<int> distSet;
        distSet.insert(0);
        for (int core : coreDistances) distSet.insert(core);
        
        vector<TetCoord> selectedPoints;
        for (const auto& p : allPoints) {
            bool valid = true;
            for (const auto& anchor : anchors) {
                int d = dist(p, anchor);
                if (!distSet.count(d)) {
                    valid = false;
                    break;
                }
            }
            if (valid) selectedPoints.push_back(p);
        }
        
        int n = selectedPoints.size();
        vector<vector<bool>> adj(n, vector<bool>(n, false));
        for (int i = 0; i < n; i++) {
            adj[i][i] = true;
            for (int j = i + 1; j < n; j++) {
                int d = dist(selectedPoints[i], selectedPoints[j]);
                if (distSet.count(d)) adj[i][j] = adj[j][i] = true;
            }
        }
        
        MaxCliqueFinder finder(adj);
        vector<int> maxClique = finder.findMaxClique();
        bestCliqueSize = maxClique.size();
        bestDistanceSet = {0,2,4,6,8};
        for (int idx : maxClique) bestPoints.push_back(selectedPoints[idx]);
        testedCount = 1;
        
    } else {
        generateCombinations(0, 0);
    }
    
    // 標記完成，讓進度執行緒自然結束
    finished = true;
    
    // 給進度執行緒一點時間輸出最後一次進度
    this_thread::sleep_for(chrono::milliseconds(100));
    
    auto endTime = high_resolution_clock::now();
    auto duration = duration_cast<seconds>(endTime - startTime);
    
    // 輸出最終結果
    cout << "\n\n========================================" << endl;
    cout << "=== 最終結果 ===" << endl;
    cout << "========================================" << endl;
    cout << "耗時: " << duration.count() << " 秒" << endl;
    cout << "總共測試了 " << testedCount.load() << " 個 distance set" << endl;
    cout << "\n{ ";
    for (int d : bestDistanceSet) {
        cout << d << " ";
    }
    cout << "}" << endl;
    cout << "最大 clique 大小: " << bestCliqueSize << endl;
    cout << "\n最佳 clique：" << endl;
    
    for (size_t i = 0; i < bestPoints.size(); i++) {
        cout << i+1 << ":";
        bestPoints[i].print();
        cout << endl;
    }
    
    // 輸出 Cartesian 座標
    cout << "\nCartesian 座標" << endl;
    cout << "x,y,z" << endl;
    for (const auto& p : bestPoints) {
        double x, y, z;
        p.toCartesian(x, y, z);
        cout << x << "," << y << "," << z << endl;
    }
    
    return 0;
}
