#pragma once
// None of this workspace is part of the accepted state or captured PCG loop.
struct Predictor {
    WaterESPGrid espGrid;
    water_reciprocal::Operator esp;
    water_reciprocal::PredictorGrid fp32;
    Buffer<TensorPair> alternate;
    Buffer<double> oldMu, oldR, direction, norms;
};
