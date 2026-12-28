Read("gap/exact.g");;
s:=OutputTextFile("results/06/A3_cover/base/gap_raw.txt",false);;
SetPrintFormattingStatus(s,false);;
CLAExact(2,3,[],s,2000000,100000);;
CloseStream(s);;
QUIT;
