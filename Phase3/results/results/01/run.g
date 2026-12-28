Read("gap/exact.g");;
s:=OutputTextFile("results/01/gap_raw.txt",false);;
SetPrintFormattingStatus(s,false);;
CLAExact(3,4,[[0, 1, 2, 1]],s,2000000,100000);;
CloseStream(s);;
QUIT;
