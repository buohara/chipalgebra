// Modular multiplier r = a*b mod Q for canonical operands a, b in [0, Q).
// Barrett reduction with k = 2W and M = floor(2^(2W) / Q); the quotient estimate is low by
// at most one, so a single conditional subtraction finishes the reduction.
// Bit-exact Python mirror: chipalgebra.families.ntt.BarrettEncoding.mul
module ca_modmul_barrett #(
    parameter         W = 14,
    parameter [W-1:0] Q = 12289,
    parameter [W:0]   M = 21843
) (
    input  wire [W-1:0] a,
    input  wire [W-1:0] b,
    output wire [W-1:0] r
);
    wire [2*W-1:0] p  = a * b;
    wire [3*W:0]   pm = p * M;
    wire [W-1:0]   t  = pm[3*W-1:2*W];
    wire [2*W-1:0] tq = t * Q;
    wire [W+1:0]   d  = p[W+1:0] - tq[W+1:0];
    wire [W+1:0]   dq = d - {2'b00, Q};
    assign r = (d >= {2'b00, Q}) ? dq[W-1:0] : d[W-1:0];
endmodule
