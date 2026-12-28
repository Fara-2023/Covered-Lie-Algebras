Read("gap/exact.g");;
s:=OutputTextFile("results/05/F5/gap_raw.txt",false);;
SetPrintFormattingStatus(s,false);;
CLAExact(5,3,[[0, 1, 1, 2], [0, 2, 2, -2], [1, 2, 0, 1]],s,2000000,100000);;
CloseStream(s);;
QUIT;
