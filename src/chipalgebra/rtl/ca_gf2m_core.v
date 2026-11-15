// Arithmetic unit for GF(2^M): add, multiply, inverse. Combinational datapath with a
// registered result, valid (with `done`) the cycle after `start`.
//
// The multiplier ca_gf2m_mul is generated from the reduction polynomial. The inverse is
// a^(2^M - 2) = a^2 * a^4 * ... * a^(2^(M-1)), a chain of M-1 squarings and M-1 multiplies;
// it maps 0 to 0.
// Bit-exact Python mirror: chipalgebra.families.gf2m.GF2mEncoding
module ca_gf2m_core #(
    parameter M = 8
) (
    input  wire         clk,
    input  wire         rst,
    input  wire         start,
    input  wire [1:0]   op,      // 0 add, 1 mul, 2 inv(a), 3 pass a
    input  wire [M-1:0] a,
    input  wire [M-1:0] b,
    output reg          done,
    output reg  [M-1:0] r
);
    wire [M-1:0] prod;
    ca_gf2m_mul u_mul (.a(a), .b(b), .r(prod));

    wire [M*M-1:0] sq;    // sq[k]  = a^(2^k)
    wire [M*M-1:0] acc;   // acc[k] = a^(2^1 + ... + 2^k)
    assign sq[0 +: M]  = a;
    assign acc[0 +: M] = {{(M-1){1'b0}}, 1'b1};

    genvar k;
    generate
        for (k = 1; k < M; k = k + 1) begin : chain
            ca_gf2m_mul u_sq  (.a(sq[(k-1)*M +: M]),  .b(sq[(k-1)*M +: M]), .r(sq[k*M +: M]));
            ca_gf2m_mul u_acc (.a(acc[(k-1)*M +: M]), .b(sq[k*M +: M]),     .r(acc[k*M +: M]));
        end
    endgenerate

    always @(posedge clk) begin
        done <= start && !rst;
        if (start) begin
            case (op)
                2'd0:    r <= a ^ b;
                2'd1:    r <= prod;
                2'd2:    r <= acc[(M-1)*M +: M];
                default: r <= a;
            endcase
        end
    end
endmodule
