module;

module spatial_decomposition_device_kernels;

// Append to the dipole program only for mutual polarization. No atom or moment
// transfers are needed between iterations, including on discrete devices.
const char* const deviceKernelMutualPolarizationSource = R"CLC(
// Four planes of float4 per solve: moment, residual, search direction and A*d.
// Reduce scalar products in a fixed order, using a second pass for larger
// systems. Only this convergence record crosses the device boundary per batch.
typedef struct {
  float initial, norm, coefficient, scale, status, iterations, residual, meshGain;
} PcgState;

// Nonnegative floats have the same ordering as their unsigned bit patterns.
// Reserve the high bit for image contacts across both reduction passes, so
// even an infinite direction magnitude remains a numerical error.
typedef struct {
  float sum;
  uint maximum;
} PcgPartial;

KERNEL_GROUP_SIZE(DIPOLE_GROUP)
void pcgReduce(GLOBAL float4* RESTRICT w, GLOBAL PcgState* RESTRICT s,
               GLOBAL const float* RESTRICT alpha, GLOBAL const float4* RESTRICT field,
               VALUE_ARG(uint, n), VALUE_ARG(float, tolerance), VALUE_ARG(uint, mode),
               GLOBAL PcgPartial* RESTRICT partials, VALUE_ARG(uint, groups), CONSTANT const BondedParameters* p,
               VALUE_ARG(int, nx), VALUE_ARG(int, ny), VALUE_ARG(int, nz) KERNEL_INDEX_ARGS)
{
  LOCAL_DECL(float sums[DIPOLE_GROUP]);
  LOCAL_DECL(uint maxima[DIPOLE_GROUP]);
  const uint imageContact = 0x80000000u;
  const uint lane = LOCAL_ID();
  if (mode && s->status != 0.0f) return;
  float sum = 0.0f;
  uint maximum = 0u;
  const bool merge = groups > 1u && GLOBAL_SIZE() == DIPOLE_GROUP;
  const uint end = merge ? groups : n;
  for (uint a = GLOBAL_ID(); a < end; a += GLOBAL_SIZE())
  {
    if (merge)
    {
      sum += partials[a].sum;
      maximum = max(maximum,partials[a].maximum);
      continue;
    }
    if (mode == 1u)
    {
      sum += dot(w[2*n+a].xyz,w[3*n+a].xyz);
      maximum = max(maximum,AS_UINT(w[3*n+a].w));
      continue;
    }
    float3 r;
    if (!mode)
    {
      w[a] = w[2*n+a] = FLOAT4(0.0f,0.0f,0.0f,0.0f);
      r = field[a].xyz;
      if (field[a].w > 0.0f) maximum = imageContact;
    }
    else
    {
      w[a] += s->coefficient * w[2*n+a];
      r = w[n+a].xyz - s->coefficient*w[3*n+a].xyz;
    }
    w[n+a] = FLOAT4(r.x,r.y,r.z,0.0f);
    const float norm = alpha[a]*dot(r,r);
    sum += norm;
    // Bound ||alpha*r||_inf directly. Squaring alpha*r can underflow
    // even when the preconditioned norm is still representable.
    const float bound = alpha[a]*fmax(fabs(r.x),fmax(fabs(r.y),fabs(r.z)));
    maximum = max(maximum,AS_UINT(bound) & 0x7fffffffu);
  }
  sums[lane] = sum;
  maxima[lane] = maximum;
  LOCAL_BARRIER();
  for (uint stride = DIPOLE_GROUP/2; stride; stride /= 2)
  {
    if (lane < stride)
    {
      sums[lane] += sums[lane+stride];
      maxima[lane] = max(maxima[lane],maxima[lane+stride]);
    }
    LOCAL_BARRIER();
  }
  if (lane) return;
  if (GLOBAL_SIZE() > DIPOLE_GROUP)
  {
    partials[GROUP_ID()].sum = sums[0];
    partials[GROUP_ID()].maximum = maxima[0];
    return;
  }
  sum = sums[0];
  if (!mode && maxima[0] == imageContact)
  {
    s->status = -3.0f;
    return;
  }
  if (mode == 1u && maxima[0] != 0u)
  {
    s->status = -2.0f;
    return;
  }
  if ((AS_UINT(sum)&0x7f800000u) == 0x7f800000u || maxima[0] >= 0x7f800000u || (mode == 1u && sum <= 0.0f))
  {
    s->status = -1.0f;
    return;
  }
  if (mode == 1u)
  {
    s->coefficient = s->norm/sum;
    if ((AS_UINT(s->coefficient)&0x7f800000u) == 0x7f800000u) s->status = -1.0f;
    return;
  }
  if (!mode)
  {
    // Infinity norm of diag(mesh dimensions) * inverseCell. This also
    // covers tilted cells and changes in mesh spacing under a barostat.
    CONSTANT const float* inv = p->inverseCell;
    const float x = (float)nx*(fabs(inv[0])+fabs(inv[3])+fabs(inv[6]));
    const float y = (float)ny*(fabs(inv[1])+fabs(inv[4])+fabs(inv[7]));
    const float z = (float)nz*(fabs(inv[2])+fabs(inv[5])+fabs(inv[8]));
    s->meshGain = fmax(x,fmax(y,z));
    s->scale = 0.0f;
    s->initial = sum;
    s->iterations = 0.0f;
    s->coefficient = 0.0f;
  }
  else
  {
    s->iterations += 1.0f;
    s->coefficient = sum/s->norm;
  }
  s->norm = sum;
  s->residual = sum == 0.0f ? 0.0f : sqrt(sum/s->initial);
  s->status = s->residual <= tolerance ? 1.0f : 0.0f;
  if (sum == 0.0f && maxima[0] != 0u) s->status = -1.0f;
  if (s->status != 0.0f) return;
  // d = alpha*r + beta*d_old. Bound the full direction in mesh units
  // so each normalized component is at most one before spline spreading.
  s->scale = s->meshGain*AS_FLOAT(maxima[0]) + s->coefficient*s->scale;
  const uint exponent = AS_UINT(s->scale)&0x7f800000u;
  if (exponent == 0u || exponent == 0x7f800000u || !(s->scale > 0.0f)) s->status = -1.0f;
}

KERNEL void pcgPrepare(GLOBAL float4* RESTRICT w, GLOBAL const PcgState* RESTRICT s,
                       GLOBAL const float* RESTRICT alpha, GLOBAL const float4* RESTRICT probes,
                       GLOBAL float4* RESTRICT trial, CONSTANT const BondedParameters* p, VALUE_ARG(uint, n),
                       VALUE_ARG(int, nx), VALUE_ARG(int, ny), VALUE_ARG(int, nz) KERNEL_INDEX_ARGS)
{
  const uint a = GLOBAL_ID();
  if (a >= n) return;
  trial[2*a] = probes[2*a];
  float3 v = FLOAT3(0.0f);
  if (s->status == 0.0f)
  {
    const float3 d = alpha[a]*w[n+a].xyz + s->coefficient*w[2*n+a].xyz;
    w[2*n+a] = FLOAT4(d.x,d.y,d.z,0.0f);
    // Keep the search direction resolvable on the fixed-point assignment grid.
    v = dipoleFractional((1.0f/s->scale)*d,p->inverseCell)*FLOAT3((float)nx,(float)ny,(float)nz);
  }
  trial[2*a+1] = FLOAT4(v.x,v.y,v.z,0.0f);
}

KERNEL void pcgApply(GLOBAL float4* RESTRICT w, GLOBAL const PcgState* RESTRICT s,
                     GLOBAL const float* RESTRICT alpha, GLOBAL const float4* RESTRICT mesh,
                     CONSTANT const BondedParameters* p, GLOBAL const float4* RESTRICT position,
                     GLOBAL const float4* RESTRICT relative, GLOBAL const uint* RESTRICT slots,
                     GLOBAL const uint* RESTRICT offsets, GLOBAL const uint* RESTRICT neighbors,
                     GLOBAL const float4* RESTRICT sites, VALUE_ARG(uint, count), VALUE_ARG(uint, n),
                     VALUE_ARG(float, thole), VALUE_ARG(int, nx), VALUE_ARG(int, ny), VALUE_ARG(int, nz) KERNEL_INDEX_ARGS)
{
  const uint a = GLOBAL_ID(), i = count+a;
  if (a >= n || s->status != 0.0f) return;
  float3 result = FLOAT3(0.0f);
  if (alpha[a] > 0.0f)
  {
    const float self = (2.0f/3.0f)*p->alpha*p->alpha*p->coulombFactor*p->twoAlphaOverSqrtPi;
    const float3 dims = FLOAT3((float)nx,(float)ny,(float)nz);
    result = (1.0f/alpha[a]-self)*w[2*n+a].xyz
           + s->scale*dipoleCartesianGradient(mesh[2*a+1].xyz*dims,p->inverseCell);
    const float3 r = position[slots[a]].xyz;
    for (uint k = offsets[i]; k < offsets[i+1]; ++k)
    {
      const uint tagged = neighbors[k], j = tagged & 0x7fffffffu, b = j-count;
      if (j < count || b >= n || alpha[b] == 0.0f) continue;
      const bool exclusion = (tagged & 0x80000000u) != 0u;
      const float3 source = position[slots[b]].xyz;
      const float3 dr = exclusion ? relative[a].xyz-relative[b].xyz : bondedMinimumImage(r-source,p);
      const float rr = dot(dr,dr);
      if (!exclusion && !insideDipoleCutoff(rr,r,source,i,j,count,relative,sites,p)) continue;
      if (!exclusion && rr == 0.0f && thole == 0.0f)
      {
        // Flag a singular tensor through the finite curvature check.
        result = FLOAT3(AS_FLOAT(0x7fc00000u));
        break;
      }
      const float3 f = mutualFactors(rr,exclusion,thole,alpha[a],alpha[b],p);
      result -= momentField(f.x,f.y,w[2*n+b].xyz,dr);
    }
  }
  w[3*n+a] = FLOAT4(result.x,result.y,result.z,mesh[2*a+1].w);
}

KERNEL void pcgFinish(GLOBAL const float4* RESTRICT w, GLOBAL float4* RESTRICT induced,
                      GLOBAL float4* RESTRICT probes, GLOBAL float4* RESTRICT gradients,
                      CONSTANT const BondedParameters* p, VALUE_ARG(uint, n),
                      VALUE_ARG(int, nx), VALUE_ARG(int, ny), VALUE_ARG(int, nz) KERNEL_INDEX_ARGS)
{
  const uint a = GLOBAL_ID();
  if (a >= n) return;
  const float3 m = w[a].xyz;
  induced[a] = FLOAT4(m.x,m.y,m.z,-0.5f*dot(m,induced[a].xyz));
  const float3 v = dipoleFractional(m,p->inverseCell)*FLOAT3((float)nx,(float)ny,(float)nz);
  const float3 off = probes[2*a+1].xyz;
  const float3 g = gradients[2*a].xyz*v + FLOAT3(off.x*v.y+off.y*v.z,off.x*v.x+off.z*v.z,off.y*v.x+off.z*v.y);
  gradients[2*a] = FLOAT4(g.x,g.y,g.z,0.0f);
  probes[2*a+1] = FLOAT4(v.x,v.y,v.z,0.0f);
}
)CLC";
