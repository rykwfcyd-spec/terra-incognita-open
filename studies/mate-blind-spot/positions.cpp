/* Reads standard Lichess PGN. First pass emits early attacks, second pass
   reads the eligible player set and emits later defences. All intermediate
   files contain player names and stay local in data/. */
#include "chess.hpp"
#include <iostream>
#include <sstream>
#include <fstream>
#include <unordered_set>
#include <array>
#include <cstdio>
using namespace chess;
using namespace std;

struct Mate { int type=0; Move m=Move::NO_MOVE; }; // 0 none, 1 near, 2 far, -1 other/multiple
Mate mate(Board &b, const Movelist &ms){
    Mate r;
    for(auto m:ms){
        if(b.givesCheck(m)==CheckType::NO_CHECK) continue;
        b.makeMove(m);
        if(b.inCheck() && !movegen::anylegalmoves(b)){
            auto k=b.kingSq(b.sideToMove());
            if(r.type || b.at(m.to()).type()!=PieceType::QUEEN ||
               !attacks::queen(k,b.occ()).check(m.to().index())) r.type=-1;
            else r={Square::distance(k,m.to())>1?2:1,m};
        }
        b.unmakeMove(m);
        if(r.type<0) break;
    }
    return r;
}
struct Risk {int type=0,hit=0,n=0;};
Risk risk(Board &b,const Movelist &ms,Move played){
    Risk r;
    for(auto m:ms){
        b.makeMove(m);
        Movelist replies; movegen::legalmoves(replies,b);
        int q=mate(b,replies).type;
        b.unmakeMove(m);
        if(!q)continue;
        if(q<0 || (r.type && r.type!=q))return {};
        r.type=q; r.n++; if(m==played)r.hit=1;
    }
    if(r.n==ms.size())return {};
    return r;
}
string tag(const string &s){auto i=s.find('"'); return s.substr(i+1,s.rfind('"')-i-1);}
int main(int argc,char **argv){
    ios::sync_with_stdio(false); cin.tie(nullptr);
    unordered_set<string> elig;
    bool late=argc>1;
    string s;
    if(late){ifstream f(argv[1]);while(f>>s)elig.insert(s);}
    int day=0,base=0,inc=0,elo[2]={},ng=0,bad=0,used=0;
    string name[2],start;
    bool raw=false;
    while(getline(cin,s)){
        if(s.empty())continue;
        if(s[0]=='['){
            if(!s.compare(0,7,"[Event ")){raw=s.find("Rated ")!=string::npos; day=base=inc=elo[0]=elo[1]=0;start="";}
            if(!s.compare(0,9,"[UTCDate ")){auto d=tag(s); if(d.substr(0,8)=="2017.04.")day=atoi(d.c_str()+8);}
            if(!s.compare(0,9,"[UTCTime "))start=tag(s);
            if(!s.compare(0,7,"[White "))name[0]=tag(s);
            if(!s.compare(0,7,"[Black "))name[1]=tag(s);
            if(!s.compare(0,10,"[WhiteElo "))elo[0]=atoi(tag(s).c_str());
            if(!s.compare(0,10,"[BlackElo "))elo[1]=atoi(tag(s).c_str());
            if(!s.compare(0,13,"[TimeControl "))sscanf(tag(s).c_str(),"%d+%d",&base,&inc);
            if(!s.compare(0,5,"[FEN "))raw=false;
            continue;
        }
        if(s.substr(0,3)!="1. " || !raw || !day || (day>14)!=late || !elo[0] || !elo[1] || !(base+inc))continue;
        ng++;
        bool take[]={!late||elig.count(name[0]),!late||elig.count(name[1])};
        if(!take[0]&&!take[1])continue;
        int clocks[]={base,base},ply=0;
        Board b; ostringstream out;
        try{
            size_t pos=0;
            while(pos<s.size()){
                size_t e=s.find(' ',pos);
                if(e==string::npos)break;
                string tok=s.substr(pos,e-pos);pos=e+1;
                if(tok.empty()||tok.back()=='.')continue;
                if(tok=="*"||tok=="0-1"||tok=="1-0"||tok=="1/2-1/2")break;
                if(pos>=s.size()||s[pos]!='{')throw 1;
                size_t end=s.find('}',pos),c=s.find("[%clk ",pos);
                if(end==string::npos||c>=end)throw 1;
                int h,m,t;
                if(sscanf(s.c_str()+c+6,"%d:%d:%d",&h,&m,&t)!=3)throw 1;
                pos=end+1;
                auto play=uci::parseSan(b,tok);
                if(play==Move::NO_MOVE)throw 1;
                int i=ply%2;
                if(take[i]){
                    Movelist ms; movegen::legalmoves(ms,b);
                    auto a=mate(b,ms);
                    if((a.type>0)!=late){
                        auto d=risk(b,ms,play);
                        if((d.type>0)==late){
                            auto us=b.sideToMove();
                            out<<name[i]<<' '<<day<<' '<<start<<' '<<b.hash()<<' '<<(late?d.type:a.type)-1
                               <<' '<<(late?d.hit:play!=a.m)<<' '<<elo[i]<<' '<<elo[1-i]<<' '<<clocks[i]<<' '
                               <<base<<' '<<inc<<' '<<ms.size()<<' '<<d.n<<' '<<b.kingSq(us).index()<<' '<<b.kingSq(~us).index();
                            for(auto col:{us,~us})for(auto p:{PieceType::PAWN,PieceType::KNIGHT,PieceType::BISHOP,PieceType::ROOK,PieceType::QUEEN})
                                out<<' '<<b.pieces(p,col).count();
                            out<<' '<<ply<<' '<<tok<<' '<<b.getFen(false)<<'\n';
                        }
                    }
                }
                b.makeMove(play); clocks[i]=h*3600+m*60+t;ply++;
            }
            if(ply){cout<<out.str();used++;}
        }catch(...){bad++;}
    }
    cerr<<ng<<" "<<used<<" "<<bad<<"\n";
}
