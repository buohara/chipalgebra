// Multivector core for a Clifford algebra with NB orthogonal basis vectors.
//
// A multivector is 2^NB coefficients of W bits; blade index = bitmask of basis vectors, so the
// product of blades i and j lands on blade i^j with a sign that is a pure XOR function of the
// bits of i and j (module ca_clifford_sign, generated from the metric signature).
//
// Register file: 2^LOGR multivector registers.
// Products (GP / WEDGE / LCONT) are bilinear: P = 2^LOGP multiply lanes sweep all (i, j) blade
// pairs in 2^(2*NB) / P cycles. Within one cycle i is fixed and the lanes use distinct j, so the
// target blades i^j are distinct and the accumulators never collide. ADD / SUB / REV / MOV take
// one cycle.
//
// Load/readback port is blade-serial: write (wreg, wblade) <= wdata while !busy; rdata is a
// combinational read of (rreg, rblade).
// Bit-exact Python mirror: chipalgebra.families.clifford.CliffordModel
module ca_clifford_core #(
    parameter W    = 16,
    parameter NB   = 5,
    parameter LOGP = 3,
    parameter LOGR = 2
) (
    input  wire            clk,
    input  wire            rst,
    input  wire            start,
    input  wire [2:0]      op,
    input  wire [LOGR-1:0] rd,
    input  wire [LOGR-1:0] rs1,
    input  wire [LOGR-1:0] rs2,
    output wire            busy,
    output reg             done,
    input  wire            we,
    input  wire [LOGR-1:0] wreg,
    input  wire [NB-1:0]   wblade,
    input  wire [W-1:0]    wdata,
    input  wire [LOGR-1:0] rreg,
    input  wire [NB-1:0]   rblade,
    output wire [W-1:0]    rdata
);
    localparam NBL = 1 << NB;
    localparam P   = 1 << LOGP;
    localparam [2:0] OP_GP = 3'd0, OP_WEDGE = 3'd1, OP_LCONT = 3'd2,
                     OP_ADD = 3'd3, OP_SUB = 3'd4, OP_REV = 3'd5;  // 6, 7: MOV
    localparam [1:0] S_IDLE = 2'd0, S_RUN = 2'd1, S_WB = 2'd2, S_UN = 2'd3;
    localparam [2*NB-1:0] STEP = P;
    localparam [2*NB-1:0] LAST = {(2*NB){1'b1}} - STEP + 1'b1;

    reg [W-1:0] rf  [0:(NBL << LOGR)-1];
    reg [W-1:0] acc [0:NBL-1];

    reg [1:0]      state;
    reg [2:0]      op_r;
    reg [LOGR-1:0] rd_r, rs1_r, rs2_r;
    reg [2*NB-1:0] cnt;     // {i, j}; j advances in steps of P

    assign busy  = (state != S_IDLE);
    assign rdata = rf[{rreg, rblade}];

    wire [NB-1:0] bi  = cnt[2*NB-1:NB];
    wire [NB-1:0] bj  = cnt[NB-1:0];
    wire [W-1:0]  a_i = rf[{rs1_r, bi}];

    wire [P*W-1:0]  term_bus;
    wire [P*NB-1:0] k_bus;

    genvar l;
    generate
        for (l = 0; l < P; l = l + 1) begin : lane
            localparam [NB-1:0] L = l;
            wire [NB-1:0] jl = bj | L;
            wire neg, zero;
            ca_clifford_sign u_sign (.i(bi), .j(jl), .neg(neg), .zero(zero));
            wire keep = !zero && ((op_r == OP_GP)
                               || ((op_r == OP_WEDGE) && ((bi & jl) == {NB{1'b0}}))
                               || ((op_r == OP_LCONT) && ((bi & ~jl) == {NB{1'b0}})));
            wire [W-1:0] b_j  = rf[{rs2_r, jl}];
            wire [W-1:0] prod = a_i * b_j;
            assign term_bus[l*W +: W]   = keep ? (neg ? (~prod + 1'b1) : prod) : {W{1'b0}};
            assign k_bus[l*NB +: NB]    = bi ^ jl;
        end
    endgenerate

    // reverse negates grades 2 and 3 (mod 4): bit 1 of the popcount of the blade index
    function rev_neg;
        input [NB-1:0] b;
        integer m;
        reg [1:0] c;
        begin
            c = 2'd0;
            for (m = 0; m < NB; m = m + 1) c = c + {1'b0, b[m]};
            rev_neg = c[1];
        end
    endfunction

    integer n;

    always @(posedge clk) begin
        done <= 1'b0;
        if (rst) begin
            state <= S_IDLE;
        end else begin
            case (state)
                S_IDLE: begin
                    if (we) rf[{wreg, wblade}] <= wdata;
                    if (start) begin
                        op_r  <= op;
                        rd_r  <= rd;
                        rs1_r <= rs1;
                        rs2_r <= rs2;
                        cnt   <= {(2*NB){1'b0}};
                        for (n = 0; n < NBL; n = n + 1) acc[n] <= {W{1'b0}};
                        state <= (op <= OP_LCONT) ? S_RUN : S_UN;
                    end
                end
                S_RUN: begin
                    for (n = 0; n < P; n = n + 1)
                        acc[k_bus[n*NB +: NB]] <= acc[k_bus[n*NB +: NB]] + term_bus[n*W +: W];
                    cnt <= cnt + STEP;
                    if (cnt == LAST) state <= S_WB;
                end
                S_WB: begin
                    for (n = 0; n < NBL; n = n + 1) rf[{rd_r, n[NB-1:0]}] <= acc[n];
                    done  <= 1'b1;
                    state <= S_IDLE;
                end
                S_UN: begin
                    for (n = 0; n < NBL; n = n + 1) begin
                        case (op_r)
                            OP_ADD:  rf[{rd_r, n[NB-1:0]}] <= rf[{rs1_r, n[NB-1:0]}] + rf[{rs2_r, n[NB-1:0]}];
                            OP_SUB:  rf[{rd_r, n[NB-1:0]}] <= rf[{rs1_r, n[NB-1:0]}] - rf[{rs2_r, n[NB-1:0]}];
                            OP_REV:  rf[{rd_r, n[NB-1:0]}] <= rev_neg(n[NB-1:0])
                                         ? (~rf[{rs1_r, n[NB-1:0]}] + 1'b1) : rf[{rs1_r, n[NB-1:0]}];
                            default: rf[{rd_r, n[NB-1:0]}] <= rf[{rs1_r, n[NB-1:0]}];
                        endcase
                    end
                    done  <= 1'b1;
                    state <= S_IDLE;
                end
            endcase
        end
    end
endmodule
