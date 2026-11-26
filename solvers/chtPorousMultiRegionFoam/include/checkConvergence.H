
scalar maxContinuityRes = max(continuitySolveRes);
scalar maxMomuntumXRes = max(momentumXSolveRes);
scalar maxMomuntumYRes = max(momentumYSolveRes);
scalar maxMomuntumZRes = max(momentumZSolveRes);
scalar maxEnergyRes = max(energySolveRes);

Info<<"Residual = ( "
<<maxContinuityRes<<" , "
<<maxMomuntumXRes<<" , "
<<maxMomuntumYRes<<" , "
<<maxMomuntumZRes<<" , "
<<maxEnergyRes<<" )\n"<<endl;

convergence
= 
maxContinuityRes < continuityRes
&&
maxMomuntumXRes < momentumXRes
&&
maxMomuntumYRes < momentumYRes
&&
maxMomuntumZRes < momentumZRes
&&
maxEnergyRes < energyRes;

