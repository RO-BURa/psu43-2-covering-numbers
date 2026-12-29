# usage: gap -q -o 8g -c 'IDX:=3;; REP:="data/2_1/rep.txt";; COVER:="data/2_1/cover.txt";;' code/check.g   (IDX 3, 2, 4 for 2_1, 2_2, 2_3)
# Independent checks in GAP:
#  * G = PrimitiveGroup(112,IDX) is identified with an ATLAS group U4(3).2_x (orders and sizes of classes compared
#    with the character table library); its maximal subgroups are listed (and compared with the ATLAS for 2_1);
#  * the generators in REP define the action of G on its non-normal maximal subgroups (a homomorphism);
#  * the members of the cover (point numbers in COVER) are conjugates of non-normal maximal subgroups, and together
#    with the socle U4(3) they contain every element of G (all elements outside the socle are enumerated).
LoadPackage("primgrp"); LoadPackage("ctbllib");
G:=PrimitiveGroup(112,IDX);; N:=DerivedSubgroup(G);;
Print("G = PrimitiveGroup(112,",IDX,"), |G| = ",Size(G),", socle of order ",Size(N),", simple: ",IsSimple(N),"\n");
cc:=ConjugacyClasses(G);;
prof:=SortedList(List(cc,c->[Order(Representative(c)),Size(c)]));;
tprof:=function(t) return SortedList(List([1..NrConjugacyClasses(t)],k->[OrdersClassRepresentatives(t)[k],SizesConjugacyClasses(t)[k]])); end;;
for nm in ["U4(3).2_1","U4(3).2_2","U4(3).2_3"] do
  if prof=tprof(CharacterTable(nm)) then Print("element orders and class sizes agree with the ATLAS table of ",nm,"\n"); fi; od;
M:=MaximalSubgroupClassReps(G);;
Print("maximal classes [order, conjugates]: ",List(M,m->[Size(m),Index(G,Normalizer(G,m))]),"\n");
Print("non-normal ones self-normalising: ",ForAll(Filtered(M,m->not IsNormal(G,m)),m->Normalizer(G,m)=m),"\n");
if IDX=3 then Print("same multiset of orders as the ATLAS maxes of U4(3).2_1: ",
  SortedList(List(M,Size))=SortedList(List(Maxes(CharacterTable("U4(3).2_1")),n->Size(CharacterTable(n)))),"\n"); fi;
# read REP
lines:=SplitString(StringFile(REP),"\n");;
nums:=s->List(SplitString(s," "),Int);;
big:=[];; g112:=[];; sizes:=[];;
for l in lines do w:=SplitString(l," ");
  if w[1]="sizes" then sizes:=List(w{[2..Length(w)]},Int); fi;
  if w[1]="gen" then Add(big,PermList(List(w{[2..Length(w)]},Int)+1)); fi;
  if w[1]="gen112" then Add(g112,PermList(List(w{[2..Length(w)]},Int))); fi; od;
off:=List([1..Length(sizes)],i->Sum(sizes{[1..i-1]}));;
G2:=Group(g112);; Print("generators in REP generate G: ",G2=G,"\n");
A:=Group(big);; phi:=GroupHomomorphismByImages(G,A,g112,big);;
Print("REP action is a homomorphism: ",phi<>fail,", degree ",LargestMovedPoint(A),"\n");
pts:=List(SplitString(Chomp(StringFile(COVER))," "),Int);;
cover:=[];;
for p in pts do H:=PreImage(phi,Stabilizer(A,p+1)); Add(cover,H); od;
ok:=ForAll([1..Length(pts)],k->ForAny(M,m->Size(m)=Size(cover[k]) and not IsNormal(G,m) and IsConjugate(G,cover[k],m)));;
cls:=List(pts,p->PositionProperty([1..Length(sizes)],i->off[i]<=p and p<off[i]+sizes[i]));;
ok2:=ForAll([1..Length(pts)],k->Index(G,cover[k])=sizes[cls[k]]);;
Print("cover: ",Length(cover)," members, all conjugates of non-normal maximal subgroups: ",ok," (indices as in REP: ",ok2,")\n");
Print("members by order: ",Collected(List(cover,Size)),"\n");
base:=BaseStabChain(StabChain(G));;
key:=g->Sum([1..Length(base)],i->(base[i]^g-1)*112^(i-1));;
keys:=[];;
for H in cover do for h in H do if not h in N then Add(keys,key(h)); fi; od; od;
keys:=Set(keys);;
Print("distinct elements outside the socle in the members: ",Length(keys)," of ",Size(G)-Size(N),"\n");
Print("COVER CHECK ",ok and ok2 and Length(keys)=Size(G)-Size(N)," : sigma(G) <= 1 + ",Length(cover)," = ",1+Length(cover),"\n");
QUIT;
