module tb;
reg clk=0,reset=1,start=0,mode_dac=0,acq_done=0,settle_done=0,cmp_valid=0,cmp_ge=0,cmp_fault=0;
reg [11:0] din=0;wire [11:0] dac_cmd,code;wire track,settle,evaluate,busy,valid,fault;
converter dut( clk,reset,start,mode_dac,acq_done,settle_done,cmp_valid,cmp_ge,cmp_fault,din,dac_cmd,code,track,settle,evaluate,busy,valid,fault);
task tick;begin #5;clk=1;#5;clk=0;#1;end endtask
integer k,j;
initial begin tick;reset=0;
for(k=0;k<4096;k=k+1)begin
 start=1;tick;start=0;if(!track||!busy)$fatal;
 acq_done=1;tick;acq_done=0;
 for(j=0;j<12;j=j+1)begin
 if(!settle||evaluate)$fatal;
 tick;if(!settle)$fatal;
 settle_done=1;tick;settle_done=0;if(!evaluate)$fatal;
 cmp_ge=(k>=dac_cmd);cmp_valid=1;tick;cmp_valid=0;
 end
 if(!valid||busy||code!==k[11:0])$fatal(1,"ADC %d %d",k,code);
 mode_dac=1;din=k;start=1;tick;start=0;if(dac_cmd!==din||!settle)$fatal;
 settle_done=1;tick;settle_done=0;if(!valid||busy)$fatal;mode_dac=0;
end
start=1;tick;start=0;acq_done=1;tick;acq_done=0;settle_done=1;tick;settle_done=0;
cmp_fault=1;cmp_valid=1;tick;if(!fault||valid||busy)$fatal;
$display("ADC4096 DAC4096 FAULT1 PASS");$finish;end
endmodule
