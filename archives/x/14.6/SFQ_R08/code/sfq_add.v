// Technology-independent classical logic contract, NOT a mapped SFQ cell netlist.
// One pulse-present bit is represented by 1 at each sampling boundary.
// The clock, splitters, reset, pulse-to-level interfaces and timing need physical mapping.
module sfq_add #(parameter WIDTH=32)(
  input wire clk, input wire reset, input wire valid_in,
  input wire [WIDTH-1:0] a, b,
  output reg valid_out, output reg [WIDTH-1:0] sum
);
  wire [WIDTH:0] carry;
  wire [WIDTH-1:0] comb;
  assign carry[0]=1'b0;
  genvar j;
  generate for(j=0;j<WIDTH;j=j+1) begin : fa
    assign comb[j]=a[j]^b[j]^carry[j];
    assign carry[j+1]=(a[j]&b[j])|(a[j]&carry[j])|(b[j]&carry[j]);
  end endgenerate
  always @(posedge clk) begin
    if(reset) begin valid_out<=1'b0; sum<={WIDTH{1'b0}}; end
    else begin valid_out<=valid_in; if(valid_in) sum<=comb; end
  end
endmodule
