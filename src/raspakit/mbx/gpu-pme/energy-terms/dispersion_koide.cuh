// Derived from MBX 0e01b75 disptools.cpp. See its license and copyright.
/******************************************************************************
Copyright 2019 The Regents of the University of California.
All Rights Reserved.

Permission to copy, modify and distribute any part of this Software for
educational, research and non-profit purposes, without fee, and without
a written agreement is hereby granted, provided that the above copyright
notice, this paragraph and the following three paragraphs appear in all
copies.

Those desiring to incorporate this Software into commercial products or
use for commercial purposes should contact the:
Office of Innovation & Commercialization
University of California, San Diego
9500 Gilman Drive, Mail Code 0910
La Jolla, CA 92093-0910
Ph: (858) 534-5815
FAX: (858) 534-7345
E-MAIL: invent@ucsd.edu

IN NO EVENT SHALL THE UNIVERSITY OF CALIFORNIA BE LIABLE TO ANY PARTY FOR
DIRECT, INDIRECT, SPECIAL, INCIDENTAL, OR CONSEQUENTIAL DAMAGES, INCLUDING
LOST PROFITS, ARISING OUT OF THE USE OF THIS SOFTWARE, EVEN IF THE UNIVERSITY
OF CALIFORNIA HAS BEEN ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

THE SOFTWARE PROVIDED HEREIN IS ON AN "AS IS" BASIS, AND THE UNIVERSITY OF
CALIFORNIA HAS NO OBLIGATION TO PROVIDE MAINTENANCE, SUPPORT, UPDATES,
ENHANCEMENTS, OR MODIFICATIONS. THE UNIVERSITY OF CALIFORNIA MAKES NO
REPRESENTATIONS AND EXTENDS NO WARRANTIES OF ANY KIND, EITHER IMPLIED OR
EXPRESS, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF
MERCHANTABILITY OR FITNESS FOR A PARTICULAR PURPOSE, OR THAT THE USE OF THE
SOFTWARE WILL NOT INFRINGE ANY PATENT, TRADEMARK OR OTHER RIGHTS.
******************************************************************************/

__device__ inline double koideC6(const double& x)
{
  // x is in Bohr

  double xp[10];
  xp[0] = 1.0;
  for (size_t i = 1; i < 10; ++i) xp[i] = xp[i - 1] * x;

  const double e2 = std::exp(-2.0 * x);
  const double e4 = e2 * e2;  // exp(-4x)

  // ---- A(x) ----
  const double polyA = (89.0 / 1728.0) * xp[3] + (89.0 / 864.0) * xp[4] + (119.0 / 1296.0) * xp[5] +
                       (5.0 / 108.0) * xp[6] + (11.0 / 810.0) * xp[7] + (1.0 / 486.0) * xp[8] + (1.0 / 8505.0) * xp[9];

  // ---- B(x) ----
  const double polyB = 1.0 + 2.0 * x + 2.0 * xp[2] + (4.0 / 3.0) * xp[3] + (2.0 / 3.0) * xp[4] +
                       (1699.0 / 6480.0) * xp[5] + (259.0 / 3240.0) * xp[6] + (197.0 / 11340.0) * xp[7] +
                       (19.0 / 8505.0) * xp[8] + (1.0 / 8505.0) * xp[9];

  return (e4 / 2.0) * (polyA * polyA) + (1.0 - e2 * polyB) * (1.0 - e2 * polyB);
}
__device__ inline double koideC8(const double& x)
{
  // x is in Bohr

  double xp[12];
  xp[0] = 1.0;
  for (size_t i = 1; i < 12; ++i) xp[i] = xp[i - 1] * x;

  const double e2 = std::exp(-2.0 * x);
  const double e4 = e2 * e2;  // exp(-4x)

  // ---- A(x) ----
  const double polyA = (47.0 / 8640.0) * xp[5] + (47.0 / 4320.0) * xp[6] + (7.0 / 720.0) * xp[7] +
                       (2.0 / 405.0) * xp[8] + (209.0 / 141750.0) * xp[9] + (11.0 / 47250.0) * xp[10] +
                       (1.0 / 70875.0) * xp[11];

  // ---- B(x) ----
  const double polyB = 1.0 + 2.0 * x + 2.0 * xp[2] + (4.0 / 3.0) * xp[3] + (2.0 / 3.0) * xp[4] + (4.0 / 15.0) * xp[5] +
                       (4.0 / 45.0) * xp[6] + (109.0 / 4320.0) * xp[7] + (13.0 / 2160.0) * xp[8] +
                       (211.0 / 189000.0) * xp[9] + (19.0 / 141750.0) * xp[10] + (1.0 / 141750.0) * xp[11];

  return (e4 / 6.0) * (polyA * polyA) + (1.0 - e2 * polyB) * (1.0 - e2 * polyB);
}
