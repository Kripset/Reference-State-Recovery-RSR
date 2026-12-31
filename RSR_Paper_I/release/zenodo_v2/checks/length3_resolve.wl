(* Length-3 chain sign classes: decide every (class, signature) pair exactly by
   quantifier elimination over the reals (Resolve = cylindrical algebraic decomposition).
   No randomness. B = -A = [[b0,1,0],[c0,b1,1],[0,c1,b2]] after diagonal scaling;
   a class is (signs of b, signs of c); a signature is the sign of the trailing minors
   (det B > 0 always; sig[[2]] = sign of det B[1..2], sig[[3]] = sign of b2).
   Positive stability: E1, E2, E3 > 0 and E1 E2 - E3 > 0.
   Run in Mathematica / Wolfram Engine. Output on 24 Dec 2026: {288, 30, 258, 25}
   = pairs, pairs that occur, pairs certified empty, potentially stable classes. *)
classes = Flatten[Table[{{s0,s1,s2},{k0,k1}},{s0,{-1,0,1}},{s1,{-1,0,1}},{s2,{-1,1}},{k0,{-1,1}},{k1,{-1,1}}],4];
test[{bs_,ks_},sig_]:=Module[{b,c0,c1,vars,e1,e2,e3,cons,bv},
 bv=Table[If[bs[[i]]==0,0,b[i]],{i,3}]; vars=Join[Cases[bv,_b],{c0,c1}];
 e1=Total[bv]; e2=bv[[1]]bv[[2]]-c0+bv[[1]]bv[[3]]+bv[[2]]bv[[3]]-c1; e3=bv[[1]](bv[[2]]bv[[3]]-c1)-c0 bv[[3]];
 cons=And@@Join[Table[If[bs[[i]]!=0,bs[[i]] b[i]>0,True],{i,3}],{ks[[1]]c0>0,ks[[2]]c1>0,e1>0,e2>0,e3>0,e1 e2-e3>0,
   sig[[2]](bv[[2]]bv[[3]]-c1)>0,sig[[3]]bv[[3]]>0}];
 Resolve[Exists[Evaluate[vars],cons],Reals]];
sigs={{1,1,1},{1,1,-1},{1,-1,1},{1,-1,-1}};
res=Flatten[Table[{cl,sg,test[cl,sg]},{cl,classes},{sg,sigs}],1];
Print[{Length[res],Count[res,{_,_,True}],Count[res,{_,_,False}],Length[Union[Cases[res,{cl_,_,True}:>cl]]]}]
