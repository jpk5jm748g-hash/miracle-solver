// Generic full digital sequencing interface, one qualified comparison per bit.
// Physical acquisition, settling, clocks, trim DAC, and comparator valid are handshakes.
module converter(input wire clk,reset,start,mode_dac,acq_done,settle_done,cmp_valid,cmp_ge,cmp_fault,
 input wire [11:0] din, output reg [11:0] dac_cmd,code,
 output reg track,settle,evaluate,busy,valid,fault);
 reg [2:0] state;
 reg [11:0] base;
 reg [3:0] pos;
 localparam IDLE=0,ACQ=1,SETTLE=2,EVAL=3,DAC=4;
 wire [11:0] acc=cmp_ge?dac_cmd:base;
 always @(posedge clk) begin
  if(reset) begin state<=IDLE;dac_cmd<=0;code<=0;track<=0;settle<=0;evaluate<=0;busy<=0;valid<=0;fault<=0;base<=0;pos<=0;end
  else begin valid<=0;fault<=0;
   case(state)
    IDLE: if(start) begin busy<=1; if(mode_dac)begin dac_cmd<=din;settle<=1;state<=DAC;end
      else begin track<=1;dac_cmd<=0;base<=0;state<=ACQ;end end
    ACQ: if(acq_done)begin track<=0;dac_cmd<=12'h800;pos<=11;settle<=1;state<=SETTLE;end
    SETTLE: if(settle_done)begin settle<=0;evaluate<=1;state<=EVAL;end
    EVAL: if(cmp_fault)begin evaluate<=0;busy<=0;fault<=1;state<=IDLE;end
      else if(cmp_valid)begin evaluate<=0;base<=acc;
       if(pos==0)begin code<=acc;dac_cmd<=acc;busy<=0;valid<=1;state<=IDLE;end
       else begin pos<=pos-1;dac_cmd<=acc|(12'h1<<(pos-1));settle<=1;state<=SETTLE;end end
    DAC:if(settle_done)begin settle<=0;busy<=0;valid<=1;state<=IDLE;end
    default:begin state<=IDLE;track<=0;settle<=0;evaluate<=0;busy<=0;fault<=1;end
   endcase
  end
 end
endmodule
