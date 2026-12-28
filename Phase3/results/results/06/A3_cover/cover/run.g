Read("gap/exact.g");;
s:=OutputTextFile("results/06/A3_cover/cover/gap_raw.txt",false);;
SetPrintFormattingStatus(s,false);;
CLAExact(2,6,[[0, 1, 3, 1], [0, 2, 4, 1], [1, 2, 5, 1]],s,2000000,100000);;
CloseStream(s);;
QUIT;
