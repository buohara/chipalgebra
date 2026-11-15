// True dual-port RAM, synchronous read (old data on read-during-write).
// Written in the form Quartus infers as M20K blocks.
module ca_dpram #(
    parameter W  = 14,
    parameter AW = 10
) (
    input  wire          clk,
    input  wire          we_a,
    input  wire [AW-1:0] addr_a,
    input  wire [W-1:0]  din_a,
    output reg  [W-1:0]  dout_a,
    input  wire          we_b,
    input  wire [AW-1:0] addr_b,
    input  wire [W-1:0]  din_b,
    output reg  [W-1:0]  dout_b
);
    reg [W-1:0] mem [0:(1<<AW)-1];

    always @(posedge clk) begin
        if (we_a) mem[addr_a] <= din_a;
        dout_a <= mem[addr_a];
    end

    always @(posedge clk) begin
        if (we_b) mem[addr_b] <= din_b;
        dout_b <= mem[addr_b];
    end
endmodule
