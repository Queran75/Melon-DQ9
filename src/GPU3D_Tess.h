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

#ifndef GPU3D_TESS_H
#define GPU3D_TESS_H

#include <vector>
#include <unordered_map>
#include <algorithm>
#include "types.h"
#include "GPU3D.h"

namespace melonDS
{

// Builds a smoothed, subdivided copy of a frame's geometry (curved PN
// triangles). Rendering-only enhancement: the emulated hardware never sees it.
class Tessellator
{
public:
    explicit Tessellator(GPU3D& gpu) : GPU(gpu) {}

    // returns false if the enhanced frame could not be built
    bool Run(const std::vector<ShadowPolygon>& polys, const std::vector<s32>& proj, int level);
    double Shading = 0; // 0 = off, 1 = full soft shading

private:
    struct TVert
    {
        double Eye[3];
        int Weld;
    };

    struct TTri
    {
        int Poly;       // source polygon
        int Corner[3];  // corner indices in the source polygon
        int V[3];       // TVert indices
        double N[3];    // face normal (area-weighted)
        double CN[3][3]; // smoothed corner normals
    };

    struct TEdge
    {
        int A, B;            // weld ids, A < B
        int Proj;
        bool Curved;
        int NumTris;
        double NormalSumA[3], NormalSumB[3];
        double FaceN0[3];
        bool Crease;
        u32 Tex0;
        std::vector<double> Samples; // (level-1) eye points from A to B
        std::vector<s32> SampleClip; // matching clip coords, 4 per point
        double CtrlA[3], CtrlB[3];
        double EyeA[3], EyeB[3];
        s32 ClipA[4], ClipB[4];
    };

    GPU3D& GPU;

    struct BVHNode { double Lo[3], Hi[3]; int Left = -1, First = 0, Count = 0; };
    std::vector<BVHNode> Nodes;
    std::vector<double> BoxLo, BoxHi, Cent;
    std::vector<int> Order;

    std::vector<TVert> Verts;
    std::vector<TTri> Tris;
    std::vector<TEdge> Edges;
    std::unordered_map<u64, int> WeldMap;
    std::unordered_map<u64, int> EdgeMap;
    std::vector<std::vector<int>> WeldTris; // weld id -> tri indices

    int GetWeld(int proj, const s32* eye);
    TEdge& GetEdge(int wa, int wb, int proj, bool& created);
    void GuardEdges(const std::vector<ShadowPolygon>& polys);
    double ShadeFactor(const double* n) const;
};

}

#endif
