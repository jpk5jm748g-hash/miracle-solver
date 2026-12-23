`timescale 1ns/1ps
module tb_sfq_prefix32;
reg clk=0,reset=1,valid_in=0; reg [31:0] a=0,b=0;
wire valid_out; wire [31:0] sum; reg [31:0] expected[0:18]; reg [18:0] flags=0;
integer i,j; reg [31:0] seed=32'h4d39a123;
sfq_prefix32 dut(clk,reset,valid_in,a,b,valid_out,sum);
always #5 clk=~clk;
initial begin
for(j=0;j<19;j=j+1) expected[j]=0;
@(posedge clk); #1; if(valid_out!==0 || sum!==0) $fatal(1,"reset");
for(i=0;i<10040;i=i+1) begin
 @(negedge clk); reset=0; valid_in=(i<10020 && i%7!=0);
 seed=1664525*seed+1013904223; a=seed; seed=1664525*seed+1013904223; b=seed;
 if(i==1) begin a=32'hffffffff;b=1;end
 if(i==2) begin a=32'hffffffff;b=32'hffffffff;end
 @(posedge clk); for(j=18;j>0;j=j-1) expected[j]=expected[j-1]; expected[0]=a+b; flags={flags[17:0],valid_in};
 #1; if(valid_out!==flags[18]) $fatal(1,"valid latency"); if(valid_out && sum!==expected[18]) $fatal(1,"addition mismatch");
end
$display("PASS: 10040 pipelined cycles with bubbles and drain"); $finish;
end
endmodule
