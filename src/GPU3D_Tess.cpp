/*
    Copyright 2016-2026 melonDS team

    This file is part of melonDS.

    melonDS is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License as published by the Free
    Software Foundation, either version 3 of the License, or (at your option)
    any later version.

    melonDS is distributed in the hope that it will be useful, but WITHOUT ANY
    WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
    FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

    You should have received a copy of the GNU General Public License along
    with melonDS. If not, see http://www.gnu.org/licenses/.
*/

#include <cmath>
#include <cstring>
#include <cstdlib>
#include "GPU3D_Tess.h"
#include "Platform.h"

namespace melonDS
{

// faces meeting at more than this angle keep a hard edge
static const double SmoothCos = 0.5; // 60 degrees
// eye-space welding grid (eye units are 1/4096 of a model unit)
static const int WeldShift = 5;
// the curve's offset from the straight edge is at most this share of its length
static const double MaxBulgeRatio = 0.12;
// extra clearance kept by the proximity guard (eye units: 1/4096 model unit)
static const double GuardMargin = 64.0;

static inline void Sub(double* r, const double* a, const double* b) { r[0]=a[0]-b[0]; r[1]=a[1]-b[1]; r[2]=a[2]-b[2]; }
static inline double Dot(const double* a, const double* b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
static inline void Cross(double* r, const double* a, const double* b)
{
    r[0] = a[1]*b[2]-a[2]*b[1]; r[1] = a[2]*b[0]-a[0]*b[2]; r[2] = a[0]*b[1]-a[1]*b[0];
}
static inline double Len(const double* a) { return std::sqrt(Dot(a, a)); }
static inline void Normalize(double* a)
{
    double l = Len(a);
    if (l > 1e-12) { a[0] /= l; a[1] /= l; a[2] /= l; }
}

// soft key light from the upper left, in eye space (camera looks down -Z)
double Tessellator::ShadeFactor(const double* n) const
{
    static const double L[3] = {-0.45, 0.75, 0.48};
    // the normal's sign follows the polygon winding; face the camera
    double nn[3] = {n[0], n[1], n[2]};
    if (nn[2] < 0) { nn[0] = -nn[0]; nn[1] = -nn[1]; nn[2] = -nn[2]; }
    double d = Dot(nn, L) / 1.0;
    if (d < 0) d = 0;
    // brightness: 1 where lit head-on, darker on the shadow side
    double lit = (1.0 - Shading) + Shading * (0.55 + 0.45 * d) / 1.0;
    return lit * (1.0 + 0.10 * Shading);
}

int Tessellator::GetWeld(int proj, const s32* eye)
{
    u64 key = ((u64)(proj & 0xFFF) << 52)
            ^ ((u64)((eye[0] >> WeldShift) & 0x1FFFF) << 34)
            ^ ((u64)((eye[1] >> WeldShift) & 0x1FFFF) << 17)
            ^ ((u64)((eye[2] >> WeldShift) & 0x1FFFF));
    auto it = WeldMap.find(key);
    if (it != WeldMap.end()) return it->second;
    int id = (int)WeldTris.size();
    WeldTris.emplace_back();
    WeldMap.emplace(key, id);
    return id;
}

Tessellator::TEdge& Tessellator::GetEdge(int wa, int wb, int proj, bool& created)
{
    if (wa > wb) std::swap(wa, wb);
    u64 key = ((u64)(u32)wa << 32) | (u32)wb;
    auto it = EdgeMap.find(key);
    if (it != EdgeMap.end()) { created = false; return Edges[it->second]; }
    created = true;
    EdgeMap.emplace(key, (int)Edges.size());
    Edges.emplace_back();
    TEdge& e = Edges.back();
    e.A = wa; e.B = wb; e.Proj = proj;
    e.NumTris = 0; e.Crease = false; e.Curved = false;
    memset(e.NormalSumA, 0, sizeof(e.NormalSumA));
    memset(e.NormalSumB, 0, sizeof(e.NormalSumB));
    return e;
}

static double PointTriDist2(const double* p, const double* a, const double* b, const double* c)
{
    // Ericson, Real-Time Collision Detection, 5.1.5
    double ab[3], ac[3], ap[3], bp[3], cp[3], q[3];
    Sub(ab, b, a); Sub(ac, c, a); Sub(ap, p, a);
    double d1 = Dot(ab, ap), d2 = Dot(ac, ap);
    auto dist2 = [&](const double* x) { double d[3]; Sub(d, p, x); return Dot(d, d); };
    if (d1 <= 0 && d2 <= 0) return dist2(a);
    Sub(bp, p, b);
    double d3 = Dot(ab, bp), d4 = Dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return dist2(b);
    double vc = d1*d4 - d3*d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0)
    { double v = d1 / (d1 - d3); for (int i = 0; i < 3; i++) q[i] = a[i] + v*ab[i]; return dist2(q); }
    Sub(cp, p, c);
    double d5 = Dot(ab, cp), d6 = Dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return dist2(c);
    double vb = d5*d2 - d1*d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0)
    { double w = d2 / (d2 - d6); for (int i = 0; i < 3; i++) q[i] = a[i] + w*ac[i]; return dist2(q); }
    double va = d3*d6 - d5*d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
    { double w = (d4 - d3) / ((d4 - d3) + (d5 - d6)); for (int i = 0; i < 3; i++) q[i] = b[i] + w*(c[i]-b[i]); return dist2(q); }
    double den = 1 / (va + vb + vc), v = vb * den, w = vc * den;
    for (int i = 0; i < 3; i++) q[i] = a[i] + ab[i]*v + ac[i]*w;
    return dist2(q);
}

void Tessellator::GuardEdges(const std::vector<ShadowPolygon>& polys)
{
    if (Tris.empty()) return;

    // bounding volume hierarchy over the triangles (median split)
    size_t n = Tris.size();
    BoxLo.resize(n * 3); BoxHi.resize(n * 3); Cent.resize(n * 3);
    Order.resize(n);
    for (size_t i = 0; i < n; i++)
    {
        Order[i] = (int)i;
        for (int c = 0; c < 3; c++)
        {
            double a = Verts[Tris[i].V[0]].Eye[c], b = Verts[Tris[i].V[1]].Eye[c], d = Verts[Tris[i].V[2]].Eye[c];
            BoxLo[i*3+c] = std::min(a, std::min(b, d));
            BoxHi[i*3+c] = std::max(a, std::max(b, d));
            Cent[i*3+c] = (a + b + d) / 3;
        }
    }
    Nodes.clear();
    Nodes.reserve(n * 2);
    // iterative build
    struct Range { int node, begin, end; };
    std::vector<Range> stack;
    Nodes.push_back(BVHNode{});
    stack.push_back({0, 0, (int)n});
    while (!stack.empty())
    {
        Range r = stack.back(); stack.pop_back();
        BVHNode nd;
        for (int c = 0; c < 3; c++) { nd.Lo[c] = 1e30; nd.Hi[c] = -1e30; }
        for (int i = r.begin; i < r.end; i++)
            for (int c = 0; c < 3; c++)
            {
                nd.Lo[c] = std::min(nd.Lo[c], BoxLo[Order[i]*3+c]);
                nd.Hi[c] = std::max(nd.Hi[c], BoxHi[Order[i]*3+c]);
            }
        if (r.end - r.begin <= 4)
        {
            nd.First = r.begin; nd.Count = r.end - r.begin; nd.Left = -1;
            Nodes[r.node] = nd;
            continue;
        }
        int axis = 0;
        double ext[3] = {nd.Hi[0]-nd.Lo[0], nd.Hi[1]-nd.Lo[1], nd.Hi[2]-nd.Lo[2]};
        if (ext[1] > ext[axis]) axis = 1;
        if (ext[2] > ext[axis]) axis = 2;
        int mid = (r.begin + r.end) / 2;
        std::nth_element(Order.begin() + r.begin, Order.begin() + mid, Order.begin() + r.end,
            [&](int a, int b) { return Cent[a*3+axis] < Cent[b*3+axis]; });
        nd.Left = (int)Nodes.size(); nd.Count = 0;
        Nodes[r.node] = nd;
        Nodes.push_back(BVHNode{}); Nodes.push_back(BVHNode{});
        stack.push_back({nd.Left, r.begin, mid});
        stack.push_back({nd.Left + 1, mid, r.end});
    }

    std::vector<int> qs;
    qs.reserve(64);
    for (TEdge& e : Edges)
    {
        const double* A = e.EyeA; const double* B = e.EyeB;
        double mid[3], lin[3], d[3];
        for (int c = 0; c < 3; c++)
        {
            mid[c] = (A[c] + 3*e.CtrlA[c] + 3*e.CtrlB[c] + B[c]) / 8;
            lin[c] = (A[c] + B[c]) / 2;
        }
        Sub(d, mid, lin);
        double bulge = Len(d);
        double elen; { double ab[3]; Sub(ab, B, A); elen = Len(ab); }
        if (bulge < 1.0 || bulge < 0.01 * elen) continue; // straight enough to be harmless
        double radius = 1.5 * bulge + GuardMargin;
        double r2 = radius * radius;
        // one query around both probe points
        double qlo[3], qhi[3];
        for (int c = 0; c < 3; c++)
        {
            qlo[c] = std::min(lin[c], mid[c]) - radius;
            qhi[c] = std::max(lin[c], mid[c]) + radius;
        }
        bool hit = false;
        qs.clear(); qs.push_back(0);
        while (!qs.empty() && !hit)
        {
            const BVHNode& nd = Nodes[qs.back()]; qs.pop_back();
            if (nd.Lo[0] > qhi[0] || nd.Hi[0] < qlo[0] || nd.Lo[1] > qhi[1] || nd.Hi[1] < qlo[1] ||
                nd.Lo[2] > qhi[2] || nd.Hi[2] < qlo[2]) continue;
            if (nd.Left >= 0) { qs.push_back(nd.Left); qs.push_back(nd.Left + 1); continue; }
            for (int k = nd.First; k < nd.First + nd.Count; k++)
            {
                int ti = Order[k];
                if (BoxLo[ti*3] > qhi[0] || BoxHi[ti*3] < qlo[0] || BoxLo[ti*3+1] > qhi[1] || BoxHi[ti*3+1] < qlo[1] ||
                    BoxLo[ti*3+2] > qhi[2] || BoxHi[ti*3+2] < qlo[2]) continue;
                const TTri& o = Tris[ti];
                int w0 = Verts[o.V[0]].Weld, w1 = Verts[o.V[1]].Weld, w2 = Verts[o.V[2]].Weld;
                if (w0 == e.A || w1 == e.A || w2 == e.A || w0 == e.B || w1 == e.B || w2 == e.B)
                    continue; // the edge's own fan
                const double* a = Verts[o.V[0]].Eye; const double* b = Verts[o.V[1]].Eye; const double* c = Verts[o.V[2]].Eye;
                if (PointTriDist2(lin, a, b, c) < r2 || PointTriDist2(mid, a, b, c) < r2) { hit = true; break; }
            }
        }
        if (hit)
            for (int c = 0; c < 3; c++)
            {
                e.CtrlA[c] = (2*A[c] + B[c]) / 3;
                e.CtrlB[c] = (A[c] + 2*B[c]) / 3;
            }
    }
}

static double g_prof[8]; static int g_profN = 0; static u64 g_profT; static int g_profI;
#define PROF_BEGIN() do { g_profT = Platform::GetUSCount(); g_profI = 0; } while (0)
#define PROF_MARK(x, name) do { u64 _t = Platform::GetUSCount(); g_prof[g_profI++] += _t - g_profT; g_profT = _t; } while (0)
#define PROF_END() do { if (++g_profN == 200 && getenv("MELONDS_TESS_PROFILE")) { fprintf(stderr, "setup %.2f normals %.2f edges %.2f guard %.2f samples %.2f emit %.2f ms\n", g_prof[0]/200e3, g_prof[1]/200e3, g_prof[2]/200e3, g_prof[3]/200e3, g_prof[4]/200e3, g_prof[5]/200e3); for (double& d : g_prof) d = 0; g_profN = 0; } } while (0)

static bool Eligible(const ShadowPolygon& p, const s32* proj)
{
    if (proj[11] == 0) return false;                  // orthographic: 2D / UI
    if ((p.Attr & 0x30) == 0x30) return false;        // shadow volumes
    if (((p.Attr >> 16) & 0x1F) == 0) return false;   // wireframe
    if (p.NumVertices < 3) return false;
    for (int i = 0; i < p.NumVertices; i++)
        for (int j = i + 1; j < p.NumVertices; j++)
            if (!memcmp(p.V[i].Clip, p.V[j].Clip, 16)) return false; // lines
    return true;
}

bool Tessellator::Run(const std::vector<ShadowPolygon>& polys, const std::vector<s32>& proj, int level)
{
    if (polys.empty()) return false;

    std::vector<char> eligible(polys.size());
    u32 numEligibleTris = 0, numOther = 0;
    for (size_t i = 0; i < polys.size(); i++)
    {
        eligible[i] = Eligible(polys[i], &proj[polys[i].ProjIndex * 16]);
        if (eligible[i]) numEligibleTris += polys[i].NumVertices - 2;
        else numOther++;
    }
    // keep within the enhancement's polygon budget
    while (level > 1 && numEligibleTris * level * level + numOther > MaxRenderPolygons)
        level--;
    if (level < 2) return false;
    PROF_BEGIN();

    // --- triangles, welded in eye space
    Verts.clear(); Tris.clear(); Edges.clear();
    WeldMap.clear(); EdgeMap.clear(); WeldTris.clear();
    Tris.reserve(numEligibleTris);

    std::vector<int> polyFirstVert(polys.size(), -1);
    for (size_t pi = 0; pi < polys.size(); pi++)
    {
        if (!eligible[pi]) continue;
        const ShadowPolygon& p = polys[pi];
        polyFirstVert[pi] = (int)Verts.size();
        for (int c = 0; c < p.NumVertices; c++)
        {
            TVert v;
            for (int k = 0; k < 3; k++) v.Eye[k] = p.V[c].Eye[k];
            v.Weld = GetWeld(p.ProjIndex, p.V[c].Eye);
            Verts.push_back(v);
        }
        for (int t = 0; t < p.NumVertices - 2; t++)
        {
            TTri tri;
            tri.Poly = (int)pi;
            tri.Corner[0] = 0; tri.Corner[1] = t + 1; tri.Corner[2] = t + 2;
            for (int k = 0; k < 3; k++) tri.V[k] = polyFirstVert[pi] + tri.Corner[k];
            double e1[3], e2[3];
            Sub(e1, Verts[tri.V[1]].Eye, Verts[tri.V[0]].Eye);
            Sub(e2, Verts[tri.V[2]].Eye, Verts[tri.V[0]].Eye);
            Cross(tri.N, e1, e2);
            int ti = (int)Tris.size();
            Tris.push_back(tri);
            for (int k = 0; k < 3; k++) WeldTris[Verts[tri.V[k]].Weld].push_back(ti);
        }
    }

    PROF_MARK(7, "normals");
    // --- smoothed corner normals (faces within 60 degrees of each other)
    for (TTri& tri : Tris)
    {
        double n0[3] = {tri.N[0], tri.N[1], tri.N[2]};
        Normalize(n0);
        for (int k = 0; k < 3; k++)
        {
            double acc[3] = {0, 0, 0};
            for (int oi : WeldTris[Verts[tri.V[k]].Weld])
            {
                const TTri& o = Tris[oi];
                if (polys[o.Poly].ProjIndex != polys[tri.Poly].ProjIndex) continue;
                double n1[3] = {o.N[0], o.N[1], o.N[2]};
                Normalize(n1);
                if (Dot(n0, n1) >= SmoothCos)
                    { acc[0] += o.N[0]; acc[1] += o.N[1]; acc[2] += o.N[2]; }
            }
            Normalize(acc);
            if (Len(acc) < 0.5) memcpy(acc, n0, sizeof(acc));
            memcpy(tri.CN[k], acc, sizeof(acc));
        }
    }

    PROF_MARK(5, "edges");
    // --- edges: shared boundary curves, so neighbouring patches meet exactly
    std::vector<int> triEdge(Tris.size() * 3);
    for (size_t ti = 0; ti < Tris.size(); ti++)
    {
        TTri& tri = Tris[ti];
        double nf[3] = {tri.N[0], tri.N[1], tri.N[2]};
        Normalize(nf);
        for (int k = 0; k < 3; k++)
        {
            int a = tri.V[k], b = tri.V[(k + 1) % 3];
            int wa = Verts[a].Weld, wb = Verts[b].Weld;
            bool created;
            TEdge& e = GetEdge(wa, wb, polys[tri.Poly].ProjIndex, created);
            triEdge[ti * 3 + k] = (int)(&e - &Edges[0]);
            bool aIsA = (wa == e.A);
            const double* na = tri.CN[k];
            const double* nb = tri.CN[(k + 1) % 3];
            const double* nA = aIsA ? na : nb;
            const double* nB = aIsA ? nb : na;
            for (int c = 0; c < 3; c++) { e.NormalSumA[c] += nA[c]; e.NormalSumB[c] += nB[c]; }
            if (created)
            {
                e.Tex0 = polys[tri.Poly].TexParam;
                memcpy(e.FaceN0, nf, sizeof(nf));
                memcpy(e.EyeA, Verts[aIsA ? a : b].Eye, sizeof(e.EyeA));
                memcpy(e.EyeB, Verts[aIsA ? b : a].Eye, sizeof(e.EyeB));
                const ShadowPolygon& p = polys[tri.Poly];
                const ShadowVertex& sa = p.V[tri.Corner[k]];
                const ShadowVertex& sb = p.V[tri.Corner[(k + 1) % 3]];
                memcpy(e.ClipA, aIsA ? sa.Clip : sb.Clip, 16);
                memcpy(e.ClipB, aIsA ? sb.Clip : sa.Clip, 16);
            }
            else if (Dot(e.FaceN0, nf) < SmoothCos || e.Tex0 != polys[tri.Poly].TexParam)
                e.Crease = true;
            e.NumTris++;
        }
    }

    for (TEdge& e : Edges)
    {
        const double* A = e.EyeA; const double* B = e.EyeB;
        double nA[3] = {e.NormalSumA[0], e.NormalSumA[1], e.NormalSumA[2]};
        double nB[3] = {e.NormalSumB[0], e.NormalSumB[1], e.NormalSumB[2]};
        Normalize(nA); Normalize(nB);
        double AB[3], BA[3];
        Sub(AB, B, A); Sub(BA, A, B);
        if (e.Crease || e.NumTris > 2)
        {
            for (int c = 0; c < 3; c++) { e.CtrlA[c] = (2*A[c] + B[c]) / 3; e.CtrlB[c] = (A[c] + 2*B[c]) / 3; }
        }
        else
        {
            double wA = Dot(AB, nA), wB = Dot(BA, nB);
            for (int c = 0; c < 3; c++)
            {
                e.CtrlA[c] = (2*A[c] + B[c] - wA * nA[c]) / 3;
                e.CtrlB[c] = (2*B[c] + A[c] - wB * nB[c]) / 3;
            }
        }
        // limit the bulge on long edges, so large flat-ish faces stay calm
        {
            double mid[3], lin[3], d[3];
            for (int c = 0; c < 3; c++)
            {
                mid[c] = (A[c] + 3*e.CtrlA[c] + 3*e.CtrlB[c] + B[c]) / 8;
                lin[c] = (A[c] + B[c]) / 2;
            }
            Sub(d, mid, lin);
            double bulge = Len(d), elen = Len(AB);
            double maxb = MaxBulgeRatio * elen;
            if (bulge > maxb && bulge > 0)
            {
                double k = maxb / bulge;
                for (int c = 0; c < 3; c++)
                {
                    double la = (2*A[c] + B[c]) / 3, lb = (A[c] + 2*B[c]) / 3;
                    e.CtrlA[c] = la + (e.CtrlA[c] - la) * k;
                    e.CtrlB[c] = lb + (e.CtrlB[c] - lb) * k;
                }
            }
        }
    }

    PROF_MARK(4, "ctrl");
    // proximity guard: an edge that would push into another surface lying
    // close over it (decals, grass fringes, faces painted on a body, thin
    // sheets) stays straight
    if (!getenv("MELONDS_NOGUARD")) GuardEdges(polys);

    PROF_MARK(5, "guard");
    for (TEdge& e : Edges)
    {
        const double* A = e.EyeA; const double* B = e.EyeB;
        const s32* P = &proj[e.Proj * 16];
        e.Samples.resize((level - 1) * 3);
        e.SampleClip.resize((level - 1) * 4);
        for (int s = 1; s < level; s++)
        {
            double t = (double)s / level, u = 1 - t;
            double* out = &e.Samples[(s - 1) * 3];
            double lin[3];
            for (int c = 0; c < 3; c++)
            {
                out[c] = u*u*u*A[c] + 3*u*u*t*e.CtrlA[c] + 3*u*t*t*e.CtrlB[c] + t*t*t*B[c];
                lin[c] = u*A[c] + t*B[c];
            }
            double d[3]; Sub(d, out, lin);
            for (int k = 0; k < 4; k++)
            {
                double clip = u*e.ClipA[k] + t*e.ClipB[k]
                            + (d[0]*P[k] + d[1]*P[4+k] + d[2]*P[8+k]) / 4096.0;
                e.SampleClip[(s - 1) * 4 + k] = (s32)std::lround(clip);
            }
        }
    }

    PROF_MARK(7, "samples");
    // --- emit, in submission order
    const int N = level;
    std::vector<Vertex> grid((N + 1) * (N + 2) / 2);
    std::vector<Vertex*> gridPtr(grid.size());
    auto gidx = [N](int i, int j) { return i * (N + 1) - (i * (i - 1)) / 2 + j; }; // i rows, j < N+1-i

    size_t ti = 0;
    for (size_t pi = 0; pi < polys.size(); pi++)
    {
        const ShadowPolygon& p = polys[pi];
        if (!eligible[pi])
        {
            Vertex v[4] {};
            for (int c = 0; c < p.NumVertices; c++)
            {
                memcpy(v[c].Position, p.V[c].Clip, 16);
                memcpy(v[c].Color, p.V[c].Color, 12);
                v[c].TexCoords[0] = p.V[c].TexCoords[0];
                v[c].TexCoords[1] = p.V[c].TexCoords[1];
            }
            if (!GPU.EmitEnhancedPolygon(v, p.NumVertices, p)) return false;
            continue;
        }

        const s32* P = &proj[p.ProjIndex * 16];
        for (int t = 0; t < p.NumVertices - 2; t++, ti++)
        {
            const TTri& tri = Tris[ti];
            const ShadowVertex* sv[3] = { &p.V[tri.Corner[0]], &p.V[tri.Corner[1]], &p.V[tri.Corner[2]] };
            const double* E[3] = { Verts[tri.V[0]].Eye, Verts[tri.V[1]].Eye, Verts[tri.V[2]].Eye };

            // control net: b210/b120 on edge 0-1, b021/b012 on edge 1-2, b102/b201 on edge 2-0
            double ctrl[3][2][3]; // [edge k][0: near corner k, 1: near corner k+1]
            for (int k = 0; k < 3; k++)
            {
                const TEdge& e = Edges[triEdge[ti * 3 + k]];
                bool fwd = (Verts[tri.V[k]].Weld == e.A);
                memcpy(ctrl[k][0], fwd ? e.CtrlA : e.CtrlB, 24);
                memcpy(ctrl[k][1], fwd ? e.CtrlB : e.CtrlA, 24);
            }
            double Esum[3] = {0, 0, 0}, Vsum[3] = {0, 0, 0}, b111[3];
            for (int k = 0; k < 3; k++)
                for (int c = 0; c < 3; c++)
                { Esum[c] += ctrl[k][0][c] + ctrl[k][1][c]; Vsum[c] += E[k][c]; }
            for (int c = 0; c < 3; c++)
            {
                double Ea = Esum[c] / 6, Va = Vsum[c] / 3;
                b111[c] = Ea + (Ea - Va) / 2;
            }
            const double* b210 = ctrl[0][0]; const double* b120 = ctrl[0][1];
            const double* b021 = ctrl[1][0]; const double* b012 = ctrl[1][1];
            const double* b102 = ctrl[2][0]; const double* b201 = ctrl[2][1];

            // grid point (i, j): weight of corner 1 = i/N, of corner 2 = j/N
            for (int i = 0; i <= N; i++)
            for (int j = 0; i + j <= N; j++)
            {
                Vertex& out = grid[gidx(i, j)];
                double v = (double)i / N, w = (double)j / N, u = 1 - v - w;
                if (u < 0) u = 0;
                double bary[3] = {u, v, w};

                // attributes: linear
                double shade = 1.0;
                if (Shading > 0 && ((p.Attr >> 4) & 0x3) == 0) // modulation mode only
                {
                    double n[3];
                    for (int c = 0; c < 3; c++) n[c] = u*tri.CN[0][c] + v*tri.CN[1][c] + w*tri.CN[2][c];
                    Normalize(n);
                    shade = ShadeFactor(n);
                }
                for (int c = 0; c < 3; c++)
                {
                    double col = (u*sv[0]->Color[c] + v*sv[1]->Color[c] + w*sv[2]->Color[c]) * shade;
                    if (col > (31 << 12) + 0xFFF) col = (31 << 12) + 0xFFF;
                    out.Color[c] = (s32)std::lround(col);
                }
                for (int c = 0; c < 2; c++)
                    out.TexCoords[c] = (s16)std::lround(u*sv[0]->TexCoords[c] + v*sv[1]->TexCoords[c] + w*sv[2]->TexCoords[c]);
                out.Clipped = false;

                // position: exact corners, shared edge samples, patch interior
                int corner = (i == 0 && j == 0) ? 0 : (i == N ? 1 : (j == N ? 2 : -1));
                if (corner >= 0)
                {
                    memcpy(out.Position, sv[corner]->Clip, 16);
                    continue;
                }
                int ek = -1, es = 0;
                if (j == 0)          { ek = 0; es = i; }      // corner0 -> corner1
                else if (i + j == N) { ek = 1; es = j; }      // corner1 -> corner2
                else if (i == 0)     { ek = 2; es = N - j; }  // corner2 -> corner0
                if (ek >= 0)
                {
                    const TEdge& e = Edges[triEdge[ti * 3 + ek]];
                    bool fwd = (Verts[tri.V[ek]].Weld == e.A);
                    int s = fwd ? es : N - es;
                    memcpy(out.Position, &e.SampleClip[(s - 1) * 4], 16);
                    continue;
                }
                double pos[3], lin[3], d[3];
                for (int c = 0; c < 3; c++)
                {
                    pos[c] = E[0][c]*u*u*u + E[1][c]*v*v*v + E[2][c]*w*w*w
                           + 3*b210[c]*u*u*v + 3*b120[c]*u*v*v
                           + 3*b201[c]*u*u*w + 3*b021[c]*v*v*w
                           + 3*b102[c]*u*w*w + 3*b012[c]*v*w*w
                           + 6*b111[c]*u*v*w;
                    lin[c] = u*E[0][c] + v*E[1][c] + w*E[2][c];
                }
                Sub(d, pos, lin);
                for (int k = 0; k < 4; k++)
                {
                    double clip = u*sv[0]->Clip[k] + v*sv[1]->Clip[k] + w*sv[2]->Clip[k]
                                + (d[0]*P[k] + d[1]*P[4+k] + d[2]*P[8+k]) / 4096.0;
                    out.Position[k] = (s32)std::lround(clip);
                }
            }

            if (!GPU.PrepareEnhancedVertices(grid.data(), (int)grid.size(), p, gridPtr.data())) return false;
            auto emit = [&](int a, int b, int c) {
                if (gridPtr[a] && gridPtr[b] && gridPtr[c])
                    return GPU.EmitEnhancedTriFast(gridPtr[a], gridPtr[b], gridPtr[c], p);
                Vertex tv[3] = { grid[a], grid[b], grid[c] };
                return GPU.EmitEnhancedPolygon(tv, 3, p);
            };
            for (int i = 0; i < N; i++)
            for (int j = 0; i + j < N; j++)
            {
                if (!emit(gidx(i, j), gidx(i + 1, j), gidx(i, j + 1))) return false;
                if (i + j < N - 1 && !emit(gidx(i + 1, j), gidx(i + 1, j + 1), gidx(i, j + 1))) return false;
            }
        }
    }
    PROF_MARK(0, "emit");
    PROF_END();
    return true;
}

}
