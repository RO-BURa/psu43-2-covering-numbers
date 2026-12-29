# usage: gap -q -o 3g -c 'DEG:=112;; IDX:=3;; OUT:="data/2_1/rep.txt";; SUBS:="subs.txt";;' code/export.g
# Writes the action of G = PrimitiveGroup(DEG,IDX) on its non-normal maximal subgroups (generators "gen", 0-based),
# the same generators on 112 points ("gen112"), generators of the class representatives ("rep"), and for every
# conjugacy class: order, size, centraliser order, whether it generates a maximal cyclic subgroup, whether it lies
# in the normal maximal subgroup(s), and its fixed points. SUBS gets subgroups K used by explore (kinv.py).
# GAP uses randomised methods: a new run numbers the points differently, so the certificates and covers in data/
# belong to the rep.txt shipped with them.
LoadPackage("primgrp");
G:=PrimitiveGroup(DEG,IDX);; gens:=SmallGeneratingSet(G);;
Mall:=MaximalSubgroupClassReps(G);;
Nn:=Filtered(Mall,m->IsNormal(G,m));; M:=Filtered(Mall,m->not IsNormal(G,m));;
if not ForAll(M,m->Normalizer(G,m)=m) then Error("not self-normalising"); fi;
SortBy(M,m->Index(G,m));
sz:=List(M,m->Index(G,m));;
hom:=List(M,m->FactorCosetAction(G,m));;
off:=List([1..Length(M)],i->Sum(sz{[1..i-1]}));; N:=Sum(sz);;
big:=function(g) local r,i,h; r:=[]; for i in [1..Length(M)] do h:=Image(hom[i],g);
  Append(r,List(ListPerm(h,sz[i]),x->x+off[i]-1)); od; return r; end;;
str:=l->JoinStringsWithSeparator(List(l,String)," ");;
o:=OutputTextFile(OUT,false);; SetPrintFormattingStatus(o,false);;
AppendTo(o,"order ",Size(G),"\n");
AppendTo(o,"normal ",str(List(Nn,Size)),"\n");
AppendTo(o,"sizes ",str(sz),"\n");
AppendTo(o,"names ",str(List(M,m->ReplacedString(StructureDescription(m:short)," ",""))),"\n");
for g in gens do AppendTo(o,"gen ",str(big(g)),"\n"); od;
# the same generators as permutations of the 112 points of the primitive action
for g in gens do AppendTo(o,"gen112 ",str(ListPerm(g,112)),"\n"); od;
# point off[i] (0-based) is the coset of M[i] itself; generators of M[i] in the degree-112 action
for i in [1..Length(M)] do
  if not ForAll(GeneratorsOfGroup(M[i]),g->1^Image(hom[i],g)=1) then Error("point 1 is not the trivial coset"); fi;
  AppendTo(o,"rep ",i-1," ",JoinStringsWithSeparator(List(SmallGeneratingSet(M[i]),g->str(ListPerm(g,112)))," | "),"\n"); od;
cc:=ConjugacyClasses(G);;
ord:=List(cc,c->Order(Representative(c)));;
tbl:=CharacterTable(G);; SetConjugacyClasses(tbl,cc);
pm:=List(Set(Factors(Size(G))),p->[p,PowerMap(tbl,p)]);;
ismax:=List([1..Length(cc)],c->not ForAny(pm,pp->ForAny([1..Length(cc)],d->ord[d]=pp[1]*ord[c] and pp[2][d]=c)));;
for c in [1..Length(cc)] do x:=Representative(cc[c]);; r:=big(x);;
 f:=Filtered([1..N],k->r[k]=k-1);;
 innorm:=List(Nn,n->x in n);
 AppendTo(o,"cls ",ord[c]," ",Size(cc[c])," ",Size(Centralizer(G,x))," ",ismax[c]," ",str(List(innorm,b->String(b)))," : ",str(f-1),"\n"); od;
CloseStream(o);
o:=OutputTextFile(SUBS,false);; SetPrintFormattingStatus(o,false);;
subs:=[];
for i in [1..Length(M)] do Add(subs,[Concatenation("max",String(i)),M[i]]);
  for K in MaximalSubgroupClassReps(M[i]) do if Size(K)>=48 then Add(subs,[Concatenation("max",String(i),"_",String(Size(K))),K]); fi; od; od;
for p in Set(Factors(Size(G))) do P:=SylowSubgroup(G,p); Add(subs,[Concatenation("syl",String(p)),P]); Add(subs,[Concatenation("nsyl",String(p)),Normalizer(G,P)]); od;
for s in subs do AppendTo(o,"sub ",s[1]," ",Size(s[2]),"\n");
  for g in SmallGeneratingSet(s[2]) do AppendTo(o,"g ",str(big(g)),"\n"); od; od;
CloseStream(o);
Print("export done\n");
QUIT;
