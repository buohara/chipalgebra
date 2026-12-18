// In-place radix-2 NTT core over Z/Q: one butterfly, one dual-port RAM, one twiddle ROM.
//
// The coefficient memory alternates between natural and bit-reversed order: a transform started
// on natural-order data runs Gentleman-Sande (DIF) passes and leaves the result bit-reversed; a
// transform started on bit-reversed data runs Cooley-Tukey (DIT) passes and leaves it natural.
// The `br` flag tracks the current order and the external address is bit-reversed to match, so
// the user always sees natural order and no permutation pass is ever needed.
//
// inv=1 uses the inverse twiddles (w^-k = ROM[N-k]) and appends a scaling pass by N^-1.
// Each butterfly takes two cycles (read, write).
//
// External port (only honoured while !busy): write with we/addr/wdata; read data appears on
// rdata one cycle after addr.
// Bit-exact Python mirror: chipalgebra.families.ntt.NttCoreModel
module ca_ntt_core #(
    parameter         W    = 14,
    parameter         LOGN = 10,
    parameter [W-1:0] Q    = 12289,
    parameter [W:0]   M    = 21843,
    parameter [W-1:0] NINV = 12277
) (
    input  wire            clk,
    input  wire            rst,
    input  wire            start,
    input  wire            inv,
    output wire            busy,
    output reg             done,
    input  wire [LOGN-1:0] addr,
    input  wire            we,
    input  wire [W-1:0]    wdata,
    output wire [W-1:0]    rdata
);
    localparam [2:0] S_IDLE = 3'd0, S_RD = 3'd1, S_WR = 3'd2, S_SRD = 3'd3, S_SWR = 3'd4;
    localparam [LOGN-1:0] HALF = {1'b1, {(LOGN-1){1'b0}}};
    localparam [LOGN-1:0] ONE  = {{(LOGN-1){1'b0}}, 1'b1};

    reg [2:0]      state;
    reg            br;      // 1: memory currently holds bit-reversed order
    reg            inv_r;
    reg            dit;     // direction of the running transform
    reg [LOGN-1:0] len;     // half block length
    reg [LOGN-1:0] blk;     // block start
    reg [LOGN-1:0] j;       // index within half block
    reg [LOGN-1:0] tw_idx;  // j * N / (2*len)
    reg [LOGN-1:0] tstep;   // N / (2*len)
    reg [LOGN-1:0] sc;      // scaling pass address

    function [LOGN-1:0] bitrev;
        input [LOGN-1:0] x;
        integer k;
        begin
            for (k = 0; k < LOGN; k = k + 1) bitrev[k] = x[LOGN-1-k];
        end
    endfunction

    wire idle    = (state == S_IDLE);
    wire scaling = (state == S_SRD) || (state == S_SWR);
    assign busy  = !idle;

    // ---- storage -------------------------------------------------------------------------
    wire [W-1:0] u, v, tw;
    wire [W-1:0] a_din, b_din;
    wire [LOGN-1:0] pair_a = blk | j;
    wire [LOGN-1:0] xaddr  = br ? bitrev(addr) : addr;
    wire [LOGN-1:0] a_addr = idle ? xaddr : (scaling ? sc : pair_a);
    wire [LOGN-1:0] b_addr = pair_a | len;
    wire a_we = idle ? we : ((state == S_WR) || (state == S_SWR));
    wire b_we = (state == S_WR);

    ca_dpram #(.W(W), .AW(LOGN)) u_ram (
        .clk(clk),
        .we_a(a_we), .addr_a(a_addr), .din_a(a_din), .dout_a(u),
        .we_b(b_we), .addr_b(b_addr), .din_b(b_din), .dout_b(v)
    );
    assign rdata = u;

    wire [LOGN-1:0] tw_addr = inv_r ? (~tw_idx + ONE) : tw_idx;
    ca_ntt_twiddle_rom u_rom (.clk(clk), .addr(tw_addr), .data(tw));

    // ---- butterfly -----------------------------------------------------------------------
    function [W-1:0] modadd;
        input [W-1:0] x, y;
        reg [W:0] s, sq;
        begin
            s  = {1'b0, x} + {1'b0, y};
            sq = s - {1'b0, Q};
            modadd = (s >= {1'b0, Q}) ? sq[W-1:0] : s[W-1:0];
        end
    endfunction

    function [W-1:0] modsub;
        input [W-1:0] x, y;
        reg [W:0] d;
        begin
            d = {1'b0, x} - {1'b0, y};
            modsub = d[W] ? (d[W-1:0] + Q) : d[W-1:0];
        end
    endfunction

    wire [W-1:0] dif_sum  = modadd(u, v);
    wire [W-1:0] dif_diff = modsub(u, v);
    wire [W-1:0] mul_a = (state == S_SWR) ? u : (dit ? v : dif_diff);
    wire [W-1:0] mul_b = (state == S_SWR) ? NINV : tw;
    wire [W-1:0] prod;
    ca_modmul_barrett #(.W(W), .Q(Q), .M(M)) u_mul (.a(mul_a), .b(mul_b), .r(prod));
    wire [W-1:0] dit_sum  = modadd(u, prod);
    wire [W-1:0] dit_diff = modsub(u, prod);

    assign a_din = idle ? wdata : ((state == S_SWR) ? prod : (dit ? dit_sum : dif_sum));
    assign b_din = dit ? dit_diff : prod;

    // ---- control -------------------------------------------------------------------------
    wire [LOGN:0] next_blk   = {1'b0, blk} + {len, 1'b0};
    wire          last_j     = (j == len - ONE);
    wire          last_blk   = next_blk[LOGN];
    wire          last_stage = dit ? len[LOGN-1] : len[0];

    always @(posedge clk) begin
        done <= 1'b0;
        if (rst) begin
            state <= S_IDLE;
            br    <= 1'b0;
        end else begin
            case (state)
                S_IDLE: if (start) begin
                    inv_r  <= inv;
                    dit    <= br;
                    len    <= br ? ONE : HALF;
                    tstep  <= br ? HALF : ONE;
                    blk    <= {LOGN{1'b0}};
                    j      <= {LOGN{1'b0}};
                    tw_idx <= {LOGN{1'b0}};
                    sc     <= {LOGN{1'b0}};
                    state  <= S_RD;
                end
                S_RD: state <= S_WR;
                S_WR: begin
                    state <= S_RD;
                    if (!last_j) begin
                        j      <= j + ONE;
                        tw_idx <= tw_idx + tstep;
                    end else begin
                        j      <= {LOGN{1'b0}};
                        tw_idx <= {LOGN{1'b0}};
                        if (!last_blk) begin
                            blk <= next_blk[LOGN-1:0];
                        end else begin
                            blk <= {LOGN{1'b0}};
                            if (!last_stage) begin
                                len   <= dit ? {len[LOGN-2:0], 1'b0} : {1'b0, len[LOGN-1:1]};
                                tstep <= dit ? {1'b0, tstep[LOGN-1:1]} : {tstep[LOGN-2:0], 1'b0};
                            end else begin
                                br <= ~br;
                                if (inv_r) begin
                                    state <= S_SRD;
                                end else begin
                                    state <= S_IDLE;
                                    done  <= 1'b1;
                                end
                            end
                        end
                    end
                end
                S_SRD: state <= S_SWR;
                S_SWR: begin
                    sc <= sc + ONE;
                    if (&sc) begin
                        state <= S_IDLE;
                        done  <= 1'b1;
                    end else begin
                        state <= S_SRD;
                    end
                end
                default: state <= S_IDLE;
            endcase
        end
    end
endmodule
