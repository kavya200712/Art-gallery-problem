#include <iostream>
#include <vector>
#include <algorithm>
#include <set>
#include <stack>
#include <map>
#include <cmath>
#include <fstream>
#include <queue>

using namespace std;

struct Point {
    double x, y;
    int id;
};

struct Triangle {
    Point a, b, c;
};

struct EdgeDCEL;
struct VertexDCEL {
    double x, y;
    VertexDCEL* right;
    VertexDCEL* left;
    EdgeDCEL* left_edge;
    EdgeDCEL* right_edge;
    bool isHole;
};

struct EdgeDCEL {
    VertexDCEL* u;
    VertexDCEL* v;
    VertexDCEL* helper;
    bool isDiagonal;
};

double signedAreaDCEL(const vector<VertexDCEL*>& v) {
    double area = 0;
    int n = v.size(); 
    for (int i=0; i<n; i++) area += (v[i]->x*v[(i+1)%n]->y - v[(i+1)%n]->x*v[i]->y);
    return area/2.0;
}

void reversePolygonDCEL(vector<VertexDCEL*>& v) {
    reverse(v.begin(), v.end());
    int n = v.size();
    for (int i=0; i<n; i++) {
        v[i]->left  = v[(i-1+n)%n];
        v[i]->right = v[(i+1)%n];
    }
}

class PolygonDCEL {
public:
    vector<VertexDCEL*> vertices;
    vector<vector<VertexDCEL*>> Holes;
    vector<EdgeDCEL*> edges;

    void init() {
        if (signedAreaDCEL(vertices) < 0) reversePolygonDCEL(vertices);
        int n = vertices.size();
        for(int i = 0; i < n; i++){
            vertices[i]->right = vertices[(i+1)%n];
            vertices[i]->left = vertices[(i-1+n)%n];
        }
        for(auto& h : Holes){
            if (signedAreaDCEL(h) > 0) reversePolygonDCEL(h);
            int m = h.size();
            for(int i = 0; i < m; i++){
                h[i]->right = h[(i+1)%m];
                h[i]->left = h[(i-1+m)%m];
            }
        }
        for(int i = 0; i < n; i++){
            EdgeDCEL* e = new EdgeDCEL{vertices[i], vertices[(i+1)%n], nullptr, false};
            vertices[i]->right_edge = e;
            edges.push_back(e);
        }
        for(int i=0; i<n; i++) vertices[i]->left_edge = vertices[(i-1+n)%n]->right_edge;

        for(auto& h : Holes){
            int m = h.size();
            for(int i = 0; i < m; i++){
                EdgeDCEL* e = new EdgeDCEL{h[i], h[(i+1)%m], nullptr, false};
                h[i]->right_edge = e; 
                edges.push_back(e);
            }
            for(int i=0; i<m; i++) h[i]->left_edge = h[(i-1+m)%m]->right_edge; 
        }
    }
};

double crossDCEL(VertexDCEL* a, VertexDCEL* b, VertexDCEL* c) {
    return (b->x-a->x)*(c->y-a->y)-(b->y-a->y)*(c->x-a->x);
}
bool isAboveDCEL(VertexDCEL* a, VertexDCEL* b) {
    return (a->y > b->y) || (a->y == b->y && a->x < b->x);
}
bool isConvexDCEL(VertexDCEL* v) {
    return crossDCEL(v->left, v, v->right) > 0;
}

enum TypeDCEL { START, END, SPLIT, MERGE, REGULAR };
TypeDCEL getTypeDCEL(VertexDCEL* v) {
    bool aP = isAboveDCEL(v, v->left), aN = isAboveDCEL(v, v->right);
    bool conv = isConvexDCEL(v);
    if (aP && aN) return conv ? START : SPLIT;
    if (!aP && !aN) return conv ? END : MERGE;
    return REGULAR;
}

struct CustomCompDCEL {
    double* current_y;
    CustomCompDCEL(double* y_ref) : current_y(y_ref) {}
    double getX(EdgeDCEL* e, double y) const {
        if (abs(e->u->y - e->v->y) < 1e-9) return min(e->u->x, e->v->x);
        return e->u->x + (y - e->u->y) * (e->v->x - e->u->x) / (e->v->y - e->u->y);
    }
    bool operator()(EdgeDCEL* e1, EdgeDCEL* e2) const {
        if (e1 == e2) return false;
        double x1 = getX(e1, *current_y), x2 = getX(e2, *current_y);
        if (abs(x1 - x2) > 1e-7) return x1 < x2;
        double nx1 = getX(e1, *current_y - 1.0), nx2 = getX(e2, *current_y - 1.0);
        if (abs(nx1 - nx2) > 1e-7) return nx1 < nx2;
        return e1 < e2;
    }
};

EdgeDCEL* leftXDCEL(VertexDCEL* V, set<EdgeDCEL*, CustomCompDCEL>& T, double sweep_y) {
    EdgeDCEL dummy{V, V, nullptr, false};
    auto it = T.lower_bound(&dummy);
    if (it != T.begin()) { --it; return *it; }
    return nullptr; 
}

void MakeMonotoneDCEL(PolygonDCEL &P) {
    vector<VertexDCEL*> Q = P.vertices;
    for(auto h : P.Holes) Q.insert(Q.end(), h.begin(), h.end());
    sort(Q.begin(), Q.end(), [](VertexDCEL* a, VertexDCEL* b) {
        if (abs(a->y - b->y) > 1e-9) return a->y > b->y;  
        return a->x < b->x;                  
    });
    double sweepy = 0.0;
    CustomCompDCEL comp(&sweepy);
    set<EdgeDCEL*, CustomCompDCEL> T(comp);
    
    for (auto v : Q) {
        sweepy = v->y;
        TypeDCEL type = getTypeDCEL(v);
        
        if (type == START) {
            T.insert(v->right_edge);
            v->right_edge->helper = v;
        } else if (type == END) {
            if(v->left_edge->helper && getTypeDCEL(v->left_edge->helper) == MERGE)
                P.edges.push_back(new EdgeDCEL{v->left_edge->helper, v, nullptr, true});
            T.erase(v->left_edge);
        } else if (type == SPLIT) {
            EdgeDCEL* l = leftXDCEL(v, T, sweepy);
            if (l) {
                P.edges.push_back(new EdgeDCEL{l->helper, v, nullptr, true});
                l->helper = v;
            }
            T.insert(v->right_edge);
            v->right_edge->helper = v;
        } else if (type == MERGE) {
            if(v->left_edge->helper && getTypeDCEL(v->left_edge->helper) == MERGE)
                P.edges.push_back(new EdgeDCEL{v->left_edge->helper, v, nullptr, true});
            T.erase(v->left_edge);
            EdgeDCEL* l = leftXDCEL(v, T, sweepy);
            if(l && l->helper && getTypeDCEL(l->helper) == MERGE)
                P.edges.push_back(new EdgeDCEL{l->helper, v, nullptr, true});
            if(l) l->helper = v;
        } else {
            if (isAboveDCEL(v->left, v)) { 
                if (v->left_edge->helper && getTypeDCEL(v->left_edge->helper) == MERGE)
                    P.edges.push_back(new EdgeDCEL{v->left_edge->helper, v, nullptr, true});
                T.erase(v->left_edge);
                T.insert(v->right_edge);
                v->right_edge->helper = v;
            } else {
                EdgeDCEL* l = leftXDCEL(v, T, sweepy); 
                if (l) {
                    if (l->helper && getTypeDCEL(l->helper) == MERGE)
                        P.edges.push_back(new EdgeDCEL{l->helper, v, nullptr, true});
                    l->helper = v;
                }
            }
        }
    }
}

vector<vector<VertexDCEL*>> extractPiecesDCEL(PolygonDCEL& P) {
    map<pair<VertexDCEL*, VertexDCEL*>, bool> is_diag;
    map<VertexDCEL* , vector<VertexDCEL*>> adj;
    for(EdgeDCEL* e : P.edges) {
        is_diag[{e->u, e->v}] = e->isDiagonal;
        is_diag[{e->v, e->u}] = e->isDiagonal;
        if (find(adj[e->u].begin(), adj[e->u].end(), e->v) == adj[e->u].end()) adj[e->u].push_back(e->v);
        if (find(adj[e->v].begin(), adj[e->v].end(), e->u) == adj[e->v].end()) adj[e->v].push_back(e->u);
    }
    for (auto& pair : adj) {
        VertexDCEL* center = pair.first;
        sort(pair.second.begin(), pair.second.end(), [center](VertexDCEL* a, VertexDCEL* b) {
            return atan2(a->y - center->y, a->x - center->x) < atan2(b->y - center->y, b->x - center->x);
        });
    }
    set<pair<VertexDCEL*, VertexDCEL*>> visited;
    vector<vector<VertexDCEL*>> pieces;

    for (EdgeDCEL* e : P.edges) {
        vector<pair<VertexDCEL*, VertexDCEL*>> halfEdges = {{e->u, e->v}, {e->v, e->u}};
        for (auto he : halfEdges) {
            if (visited.count(he)) continue;
            vector<VertexDCEL*> face;
            VertexDCEL* u = he.first;  VertexDCEL* v = he.second;
            while (!visited.count({u, v})) {
                visited.insert({u, v});
                face.push_back(u);
                auto& nbrs = adj[v];
                auto it = find(nbrs.begin(), nbrs.end(), u);
                int idx = (distance(nbrs.begin(), it) - 1 + nbrs.size()) % nbrs.size();
                u = v; v = nbrs[idx];
            }
            if (face.size() >= 3 && signedAreaDCEL(face) > 0) {
                bool has_diag = false, all_hole = true;
                for (int i = 0; i < face.size(); ++i) {
                    if (is_diag[{face[i], face[(i+1)%face.size()]}]) has_diag = true;
                    if (!face[i]->isHole) all_hole = false;
                }
                if (!has_diag && all_hole) continue; 
                pieces.push_back(face);
            }
        }
    }
    return pieces;
}

vector<Triangle> triangulatePieceDCEL(const vector<VertexDCEL*>& piece) {
    vector<Triangle> tris;
    int n = piece.size();
    if (n < 3) return tris;
    if (n == 3) { tris.push_back({{piece[0]->x, piece[0]->y}, {piece[1]->x, piece[1]->y}, {piece[2]->x, piece[2]->y}}); return tris; }
    int top = 0, bot = 0;
    for (int i = 1; i < n; i++) {
        if (isAboveDCEL(piece[i], piece[top])) top = i;
        if (isAboveDCEL(piece[bot], piece[i])) bot = i;
    }
    vector<pair<VertexDCEL*, bool>> sorted;
    int c = top;
    while (c != bot) { sorted.push_back({piece[c], true}); c = (c+1)%n; }
    sorted.push_back({piece[bot], true});
    c = (top - 1 + n) % n;
    while (c != bot) { sorted.push_back({piece[c], false}); c = (c-1+n)%n; }
    
    sort(sorted.begin(), sorted.end(), [](auto& a, auto& b) { return isAboveDCEL(a.first, b.first); });

    stack<pair<VertexDCEL*, bool>> S;
    S.push(sorted[0]); S.push(sorted[1]);
    for (int i = 2; i < n; i++) {
        auto curr = sorted[i];
        if (curr.second != S.top().second) {
            auto top_save = S.top();
            while (!S.empty()) {
                auto popped = S.top(); S.pop();
                if (!S.empty()) {
                    double cp = crossDCEL(curr.first, popped.first, S.top().first);
                    if (abs(cp) > 1e-6)
                        tris.push_back({{curr.first->x, curr.first->y}, {popped.first->x, popped.first->y}, {S.top().first->x, S.top().first->y}});
                }
            }
            S.push(top_save); S.push(curr);
        } else {
            auto last = S.top(); S.pop();
            while (!S.empty()) {
                auto S_top = S.top();
                double cp = crossDCEL(curr.first, last.first, S_top.first);
                bool conv = curr.second ? (cp < 0) : (cp > 0);
                if (conv) {
                    tris.push_back({{curr.first->x, curr.first->y}, {last.first->x, last.first->y}, {S_top.first->x, S_top.first->y}});
                    last = S_top; S.pop();
                } else break;
            }
            S.push(last); S.push(curr);
        }
    }
    return tris;
}

void colorAndPrint(vector<Triangle>& tris, int total_vertices, int h, ofstream& f) {
    if(tris.empty()) return;
   map<pair<double,double>, int> vertex_mask;


map<pair<pair<double,double>, pair<double,double>>, vector<int>> edge_map;

for(int i = 0; i < tris.size(); i++){
    auto t = tris[i];

    vector<pair<double,double>> v = {
        {t.a.x, t.a.y},
        {t.b.x, t.b.y},
        {t.c.x, t.c.y}
    };

    for(int j = 0; j < 3; j++){
        auto u = v[j];
        auto w = v[(j+1)%3];

        if(u > w) swap(u, w);
        edge_map[{u, w}].push_back(i);
    }
}queue<pair<int, vector<int>>> q; 
vector<bool> vis(tris.size(), false);


vis[0] = true;
vertex_mask[{tris[0].a.x, tris[0].a.y}] |= 1;
vertex_mask[{tris[0].b.x, tris[0].b.y}] |= 2;
vertex_mask[{tris[0].c.x, tris[0].c.y}] |= 4;

q.push({0, {1,2,4}});

while(!q.empty()){
    auto [idx, colors] = q.front(); q.pop();
    auto t = tris[idx];

    vector<pair<double,double>> v = {
        {t.a.x, t.a.y},
        {t.b.x, t.b.y},
        {t.c.x, t.c.y}
    };

    for(int i = 0; i < 3; i++){
        auto u = v[i];
        auto w = v[(i+1)%3];
        int cu = colors[i];
        int cw = colors[(i+1)%3];

        if(u > w){
            swap(u,w);
            swap(cu,cw);
        }

        for(int nei : edge_map[{u,w}]){
            if(vis[nei]) continue;
            vis[nei] = true;

            auto nt = tris[nei];

            vector<pair<double,double>> nv = {
                {nt.a.x, nt.a.y},
                {nt.b.x, nt.b.y},
                {nt.c.x, nt.c.y}
            };

            pair<double,double> third;
            for(auto &p : nv){
                if(p != u && p != w) third = p;
            }

            int cthird = 7 - cu - cw;
            vertex_mask[third] |= cthird;

            vector<int> next_colors(3);
            for(int k=0;k<3;k++){
                if(nv[k] == third) next_colors[k] = cthird;
                else if(nv[k] == u) next_colors[k] = cu;
                else next_colors[k] = cw;
            }

            q.push({nei, next_colors});
        }
    }
}vector<Point> group[3];

for(auto &it : vertex_mask){
    int mask = it.second;

    if(mask & 1) group[0].push_back({it.first.first, it.first.second});
    if(mask & 2) group[1].push_back({it.first.first, it.first.second});
    if(mask & 4) group[2].push_back({it.first.first, it.first.second});
}int minC = 0;
if(group[1].size() < group[minC].size()) minC = 1;
if(group[2].size() < group[minC].size()) minC = 2;

vector<Point> final_guards = group[minC];

int theoretical_bound = floor((total_vertices + 2.0*h)/3.0);


for(int c=0; c<3 && final_guards.size()<theoretical_bound; c++){
    if(c == minC) continue;

    for(auto &p : group[c]){
        if(final_guards.size() >= theoretical_bound) break;
        final_guards.push_back(p);
    }
}


while(final_guards.size() < theoretical_bound){
    final_guards.push_back(final_guards[0]);
}cout << "\nGuards Needed: " << final_guards.size()
     << " (Theoretical Bound: " << theoretical_bound << ")\n";

f << "GUARDS\n";

for(auto &g : final_guards){
    cout << g.x << " " << g.y << "\n";
    f << g.x << " " << g.y << "\n";
}
}

int main(){
    int T;
    if(!(cin >> T)) return 0;
    ofstream f("plot.txt");
    while(T--){
        PolygonDCEL P;
        int v0; cin >> v0;
        vector<Point> outerPoints(v0);
        for(int i=0;i<v0;i++){
            cin >> outerPoints[i].x >> outerPoints[i].y;
            P.vertices.push_back(new VertexDCEL{outerPoints[i].x, outerPoints[i].y, nullptr, nullptr, nullptr, nullptr, false});
        }
        
        int h; cin >> h;
        int total_vertices = v0;
        for(int i=0;i<h;i++){
            int k; cin >> k;
            vector<VertexDCEL*> hole;
            total_vertices += k;
            for(int j=0;j<k;j++){
                double hx, hy; cin >> hx >> hy;
                hole.push_back(new VertexDCEL{hx, hy, nullptr, nullptr, nullptr, nullptr, true});
            }
            P.Holes.push_back(hole);
        }

        P.init();
        MakeMonotoneDCEL(P);
        auto faces = extractPiecesDCEL(P);

        vector<Triangle> tris;
        for(auto &face : faces){
            if (signedAreaDCEL(face) < 0) reversePolygonDCEL(face);
            auto t = triangulatePieceDCEL(face);
            tris.insert(tris.end(), t.begin(), t.end());
        }

        colorAndPrint(tris, total_vertices, h, f);

        cout << "Triangles formed:\n";
        for(auto& t : tris){
            cout << "(" << t.a.x << ", " << t.a.y << ") - "
                 << "(" << t.b.x << ", " << t.b.y << ") - "
                 << "(" << t.c.x << ", " << t.c.y << ")\n";
        }

        f << "POLYGON\n";
        for(auto &p:outerPoints) f << p.x << " " << p.y << "\n";
        f << "HOLES\n" << P.Holes.size() << "\n";
        for(auto &hole : P.Holes){
            f << hole.size() << "\n";
            for(auto &v : hole) f << v->x << " " << v->y << "\n";
        }
        f << "TRIANGLES\n";
        for(auto &t:tris){
            f << t.a.x << " " << t.a.y << " "
              << t.b.x << " " << t.b.y << " "
              << t.c.x << " " << t.c.y << "\n";
        }
        f << "\n";
    }
    f.close();
    return 0;
}