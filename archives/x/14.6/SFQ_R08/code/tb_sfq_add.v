`timescale 1ns/1ps
module tb_sfq_add;
reg clk=0,reset=1,valid=0; reg [7:0] a=0,b=0;
wire valid_out; wire [7:0] sum; integer i,j;
sfq_add #(.WIDTH(8)) dut(clk,reset,valid,a,b,valid_out,sum);
always #5 clk=~clk;
initial begin
  @(posedge clk); #1;
  if(valid_out!==0 || sum!==0) $fatal(1,"reset");
  @(negedge clk); reset=0;
  for(i=0;i<256;i=i+1) for(j=0;j<256;j=j+1) begin
    @(negedge clk); a=i; b=j; valid=1;
    @(posedge clk); #1;
    if(valid_out!==1 || sum!==((i+j)&255)) $fatal(1,"addition");
  end
  @(negedge clk); valid=0;
  @(posedge clk); #1; if(valid_out!==0) $fatal(1,"valid");
  $display("PASS: 65536 8-bit pairs"); $finish;
end
endmodule
