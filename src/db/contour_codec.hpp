// File   : contour_codec.hpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: lossless entropy coder for polygon outlines: ILT mask contours, rotated and Manhattan layouts.
//
// General coders see the vertices of a contour as noise: the direction turns a little at every vertex, so
// no byte string comes back. What does repeat is the geometry, and that is what is modelled here.
//
//   * A polygon with the differences of an earlier one (same shape, elsewhere) is one number: its place in
//     the list of shapes, most recently used first.
//   * Otherwise each edge is predicted, in this order, from
//       - what followed the same two edges, or the same edge, the last time (match model),
//       - the last edge turned once more by the last turn, with a length extrapolated from the edges
//         before (a smooth curve; the length predictor is the one that did best on the edges so far),
//       - the layout's axes: the direction of the last long edge, and its perpendiculars (rotated and
//         Manhattan layouts).
//     and only the difference to the prediction is coded.
//   * All decisions go through a binary range coder with adaptive probabilities.
//
// Integer arithmetic only: every machine decodes the same outlines. Bits per vertex, chunks of 65536:
// ILT contours 8.7 (zstd -19 11.3, OASIS deflate 10.7 to 18), rotated 6.0 to 6.5, Manhattan 3.3.
// About 2 to 8 million vertices a second and thread. Coordinates: |v| < 2^30.
#pragma once
#include <cstddef>
#include <cstdint>
#include <vector>

namespace contour_codec {
// np polygons, polygon i with n[i] >= 0 vertices; xy: x and y of all vertices in turn
void encode(int64_t np, const int32_t* n, const int32_t* xy, std::vector<uint8_t>& out);
// Inverse. nv: vertices in total. false: the bytes are damaged.
bool decode(const uint8_t* b, size_t len, int64_t np, int64_t nv, int32_t* n, int32_t* xy);
}
extern "C" {
// Encode into dst; the number of bytes, or -1 when cap is too small.
int64_t contour_encode(int64_t np, const int32_t* n, const int32_t* xy, uint8_t* dst, int64_t cap);
int contour_decode(const uint8_t* b, int64_t len, int64_t np, int64_t nv, int32_t* n, int32_t* xy);   // 0 ok
}
