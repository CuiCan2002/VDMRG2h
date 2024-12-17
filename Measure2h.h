//The following ifndef/define/endif pattern is called a 
//scope guard, and prevents the C++ compiler (actually, preprocessor)
//from including a header file more than once.
#ifndef _Measure_H_
#define _Measure_H_

#include <string>
#include <iostream>
#include "itensor/all.h"

using namespace itensor;
class Measure
    {
    private:

    double t,J;
    int Nx,Ny;
    int Ifexc;
    int holespin,pairsize,holenum,sigmatj;//sigmatj=-1: sigma cdot t-J model
    std::vector<std::string> PST_t;
    int pssize;
    int Ifbasis,Ifsym;
    int IfHt,IfHJ,IfA, IfZi, Ifnh, IfPnh, IfPJs;
    //std::vector<int> irowHt, icolHt, irowHJ, icolHJ, irowA, icolA , irowZi , icolZi;
    //std::vector<std::complex<double>> valHt,valHJ, valA, valZi;
    std::vector<std::vector<int>> script;
    std::vector<double> theta_ij, theta_hv;
    std::vector<itensor::MPS> ctilde_array_psl;
    MPS phi0;
    tJ sitesnew; //the sites of phi0 with QN
    tJ sitesold; //the sites of basis without QN

    public:
    
    Measure(double t_,double J_,int Nx_, int Ny_, int Ifexc_, int holespin_,int pairsize_,int holenum_,int sigmatj_,std::vector<std::string> PST_t_,int pssize_,int Ifbasis_,int Ifsym_,int IfHt_,int IfHJ_, int IfA_, int IfZi_,int Ifnh_, int IfPnh_, int IfPJs_)
      : t(t_), J(J_),Nx(Nx_), Ny(Ny_), Ifexc(Ifexc_),holespin(holespin_),pairsize(pairsize_), holenum(holenum_),sigmatj(sigmatj_),PST_t(PST_t_),pssize(pssize_),
      Ifbasis(Ifbasis_),Ifsym(Ifsym_),IfHt(IfHt_),IfHJ(IfHJ_),IfA(IfA_), IfZi(IfZi_), Ifnh(Ifnh_), IfPnh(IfPnh_), IfPJs(IfPJs_)
        {  
            generate_theta();
            //generate_thetahv();
            generate_lattice();
            if(Ifbasis==1) load_basis();
            else 
            {
                if(IfPJs==0)
                generate_basis();
                else
                generate_indbasis();
            }

        }

    void generate_theta();

    void generate_thetahv();
    
    double get_theta(const int & h, const int & l);

    double get_thetahv(const int & v, const int & l);

    int get_pssign(std::string pstt, unsigned i);

    void ctilde(int site_i, int site_v, int pssign1, int pssign2, const itensor::MPS& phi, itensor::MPS& psi);

    void barecbasis(int site_i, int pssign, const itensor::MPS& phi, itensor::MPS& psi);

    void generate_basis();

    void generate_indbasis();

    void load_basis();

    void generate_lattice();

    void generalmeasure();

    void measureAred();

    void measureHt();

    void measureHJ();

    void measureZi();

    void measurenh();

    void measurePnh();

    void measurePJs();

    int sym_ope(int h, int sym_index);

    int sym_opevox(int v, int sym_index);

    bool Isconj(unsigned sym_index);

    std::complex<double> sym_phase(int m, int n, unsigned sym_index, unsigned hs);

    void coutbasis();

    //void coutdata();

    void write_sparse_mat(std::string filename, std::vector<int> &row, std::vector<int> &col, std::vector<std::complex<double>> &data);

    };



    void Measure::generate_theta()
    {
        if(theta_ij.size() == 0){ 
            for(int iy = 0; iy < 2*Ny - 1; iy++){ 
                for(int ix = 0; ix < 2*Nx - 1; ix++){ 
                    double dx = (double)ix - (double)(Nx - 1), dy =  ((double)iy - (double)(Ny - 1)); 
                    theta_ij.push_back(std::atan2(dy, dx)); 
                }
            }
        }
    }

    void Measure::generate_thetahv()
    {
        if(theta_hv.size() == 0){ 
            for(int iy = 0; iy < 2 * Ny - 2; iy++){
                for(int ix = 0; ix < 2 * Nx - 2; ix++){
                    double dx = (double)ix + 0.5 - (double)(Nx - 1), dy =  ((double)iy + 0.5 - (double)(Ny - 1));
                    theta_hv.push_back(std::atan2(dy, dx));
                }
            }
        }
    }

    double Measure::get_theta(const int & h, const int & l){
        int dy = (h - 1)% Ny - (l - 1)% Ny;
        int dx =  (h - 1)/Ny - (l - 1)/ Ny;
        return theta_ij[(2*Nx - 1)*(dy + (Ny - 1))+ dx + Nx - 1]; //calculate dh- dl;
    }

    double Measure::get_thetahv(const int & v, const int & l){
        int dy = (v)/(Nx - 1)  - (l - 1)% Ny;
        int dx = (v)%(Nx - 1)  - (l - 1)/ Ny;
        return theta_hv[(2*Nx - 2)*(dy + (Ny - 1))+ dx + Nx - 1]; //calculate dv- dl;
    } 

    int Measure::get_pssign(std::string pstt, unsigned i){
        if (pstt[i] == '+')
            return 1;
        else if (pstt[i] == '-')
            return -1;
        else if (pstt[i] == '0')
            return 0;
        else
            return 0;
    }

    void Measure::ctilde(int site_i, int site_v, int pssign1, int pssign2, const itensor::MPS& phi, itensor::MPS& psi) {
        auto N = Nx * Ny; 
        auto lattice = squareLattice(Nx,Ny);
        psi = phi;
        
        if(pssign1 != 0){
            for(int j = 1; j <= N; j++)
            {
                if(j==site_i) continue;
                psi.position(j);
                double theta = 0.0;
                theta = pssign1 * get_theta(site_i, j);
                auto psop = std::complex<double>(std::cos(theta) - 1, std::sin(theta))*op(sitesold,"Ndn",j);
                psop += op(sitesold,"Id",j);
                auto newpsi = psop * psi(j);
                newpsi.noPrime();
                psi.set(j,newpsi);    
            }
        }

        if(pssign2 != 0){
        for(int j = 1; j <= N; j++)
            {
                if(j==site_v) continue;
                psi.position(j);
                double theta = 0.0;
                theta = pssign2 * get_theta(site_v,j);
                auto psop = std::complex<double>(std::cos(theta) - 1, std::sin(theta))*op(sitesold,"Ndn",j);
                psop += op(sitesold,"Id",j);
                auto newpsi = psop * psi(j);
                newpsi.noPrime();
                psi.set(j,newpsi);    
            }
        }
        
        psi = removeQNs(psi);
        psi.position(site_i);
        
        if ((site_i==1)||(IfPJs==1)) sitesnew = siteInds(psi);


        int fermionsign = (site_i>site_v)?(+1):(-1);
        auto aniadn = fermionsign*op(sitesnew,"Adn",site_v);
        auto aniaup = op(sitesnew,"Aup",site_i);
        int maxsite = (site_i>site_v)?site_i:site_v;
        int minsite = (site_i<site_v)?site_i:site_v;
  

        for (int i = maxsite-1 ; i >=minsite+1; i--)
        {
            psi.position(i);
            auto jordan = op(sitesnew,"F",i);
            auto newpsi = jordan * psi(i);
            newpsi.noPrime();
            psi.set(i,newpsi);   
        }

        psi.position(site_v);
        auto newpsi = aniadn * psi(site_v);
        newpsi.noPrime();
        psi.set(site_v,newpsi);

        psi.position(site_i);
        newpsi = aniaup * psi(site_i);
        newpsi.noPrime();
        psi.set(site_i,newpsi);              

        std::cout<<"finish"<<site_i<<"and"<<site_v<<"with"<<pssign1<<"and"<<pssign2<<std::endl;

    }

    void Measure::generate_basis()
    {
        readFromFile("sites_file",sitesold);
        MPS phi0temp(sitesold);
        readFromFile("psi_file",phi0temp);
        phi0 = phi0temp;
        int N = Nx * Ny;
        for (int i = 1; i <= N ; i++)
        {
            for (int vr = i+1; vr <= N; vr ++)
            {
                for (int psr = 0; psr <pssize; psr++)
                {
                if(script[i-1][vr-1]==N*N) continue;
                MPS psil(sitesold);
                ctilde(i,vr,get_pssign(PST_t[psr],0),get_pssign(PST_t[psr],1),phi0,psil);
                ctilde_array_psl.push_back(psil);
                }
                for (int psr = 0; psr <pssize; psr++)
                {
                if(script[vr-1][i-1]==N*N) continue;
                MPS psil(sitesold);
                ctilde(vr,i,get_pssign(PST_t[psr],0),get_pssign(PST_t[psr],1),phi0,psil);
                ctilde_array_psl.push_back(psil);
                }
            }
        }
    }

    void Measure::generate_indbasis()
    {
        readFromFile("sites_file",sitesold);
        MPS phi0temp(sitesold);
        readFromFile("psi_file",phi0temp);
        phi0 = phi0temp;
        int N = Nx * Ny;
        int Pj = 6, Pvr=26 , Ppsr=0;
        if(script[Pj-1][Pvr]==N*N) abort();
        MPS psil(sitesold);
        std::cout<<"testsuccess"<<std::endl;
        ctilde(Pj,Pvr+1,get_pssign(PST_t[Ppsr],0),get_pssign(PST_t[Ppsr],1),phi0,psil);
        ctilde_array_psl.push_back(psil);
        std::cout<<"generate"<<Pj<<"and"<<Pvr<<"phasestring"<<Ppsr<<std::endl;
    }


    void Measure::load_basis()
    {
        readFromFile("sites_file",sitesold);
        MPS phi0temp(sitesold);
        readFromFile("psi_file",phi0temp);
        phi0 = phi0temp;
        auto f = h5_open("basis.h5",'r');
        std::string basisname = "basis";
        for (int i = 0; i< Nx*Ny ;i++)
        {
            std::string basisnumnew = basisname + std::to_string(i);
            MPS psil= h5_read<MPS>(f,basisnumnew);
            ctilde_array_psl.push_back(psil);
        }
        close(f);
        sitesnew = siteInds(ctilde_array_psl[0]);
        std::cout<<"success_load"<<std::endl;
    }

    void Measure::generate_lattice()
    {
        int N = Nx * Ny;
        //int Nvor = (Nx - 1)* (Ny - 1);
        script.resize(N);
        for (int k1 = 0; k1 < N; k1++){
            script[k1].resize(N);
            for (int k2 = 0; k2 < N; k2++)
                script[k1][k2] = N*N;
        }

        std::vector<std::vector<int>> index;
        int N_red = 0;
        for (int h0=0; h0 < N; h0++)
        {
            int h0x = h0/Ny, h0y = h0%Ny;
            for (int v0 = 0; v0 < N ;v0 ++)
            {
                if(v0==h0) continue;
                int v0x = v0/Ny, v0y = v0%Ny;
                if (script[h0][v0] < N*N) continue;
                int disx = std::abs(h0x-v0x), disy = std::abs(h0y-v0y);
                if ((pairsize > 0) && (disx > pairsize || disy > pairsize)) continue;
                index.push_back(std::vector<int>{h0,v0});
                script[h0][v0] = N_red;
                N_red++;
                index.push_back(std::vector<int>{v0,h0});
                script[v0][h0] = N_red;
                N_red++;
            }
        }

        std::cout << "hdim = " << N_red << ";" << std::endl;
        std::ofstream scriptfile;
        scriptfile.open("script.dat");
            for(int i = 0; i < N; i++){
                for(int j = 0; j < N - 1; j++)
                    scriptfile << script[i][j] << "\t";
            scriptfile << script[i][N-1] << std::endl;
        }
        scriptfile.close();
            
        std::ofstream indexfile;
        indexfile.open("index.dat");
        for (int k = 0; k < N_red; k++) 
                indexfile << index[k][0]<<"\t"<< index[k][1]<<std::endl;
            indexfile.close();
        indexfile.close();
    }

    void Measure::generalmeasure()
    {
        if(IfA == 1) measureAred();
        if(IfHt == 1) measureHt();
        if(IfHJ == 1) measureHJ();
        if(IfZi == 1) measureZi();
        if(Ifnh == 1) measurenh(); 
        if(IfPnh == 1) measurePnh();
        if(IfPJs == 1) measurePJs();
    }

    void Measure::measureAred()
    {
        auto N = Nx * Ny;
        //int Nvor =(Nx - 1)* (Ny - 1);
        int sym_num = (Nx == Ny)? (7):(3);
        if (Ifsym==0) sym_num = 0 ;
        std::vector<int>  irowA, icolA;
        std::vector<std::complex<double>>  valA;
        std::vector<std::vector<bool>> label_visited((pssize*N)*(N),std::vector<bool>((pssize*N)*(N)));
        for (int j = 0; j < (pssize*N)*N;j++)
        for(int i = 0; i < (pssize*N)*N; i++)
            label_visited[i][j] = 0;
        for (int psr=0; psr< pssize; psr++){
        for (int psl=0; psl< pssize; psl++){   
        for (int vr = 0; vr < N; vr++){
            for (int vl = 0; vl < N; vl++){

                for (int i = 1; i <= N; i++){
                    for (int j = 1; j <= N; j++)
                    {
                        if (Ifexc==0) {
                            bool exctest= (((i==j)&&(vr==vl)) || ((i==vr+1)&&(j==vl+1)));
                            if(!exctest) continue;
                        }
                        std::cout<<i<<"_"<<j<<"and"<<psl<<"_"<<psr<<std::endl; 
                        if ((label_visited[pssize*(N*(i-1)+vl)+psl][pssize*(N*(j-1)+vr)+psr])||(label_visited[pssize*(N*(j-1)+vr)+psr][pssize*(N*(i-1)+vl)+psl])) continue;
                        if ((script[i-1][vl]==N*N)||(script[j-1][vr]==N*N)) continue;
                        int matele_r = script[j-1][vr]+1; int matele_l = script[i-1][vl]+1;
                        std::cout<<matele_l<<"with"<<matele_r<<std::endl;
                        //std::cout<<matele_l<<"and"<<matele_r<<"with"<<vl<<"and"<<vr<<std::endl;
                        std::complex<double> Avalue = innerC(ctilde_array_psl[pssize*(matele_l-1)+psl],ctilde_array_psl[pssize*(matele_r-1)+psr]);
                        if(std::abs(Avalue)<1e-15) Avalue=0;
                        for (int sym_index = 0; sym_index < sym_num + 1; sym_index++){
                            int S_i=sym_ope(i,sym_index),S_j=sym_ope(j,sym_index),S_vl=sym_ope(vl+1,sym_index)-1,S_vr=sym_ope(vr+1,sym_index)-1;
                            if ((label_visited[pssize*(N*(S_i-1)+S_vl)+psl][pssize*(N*(S_j-1)+S_vr)+psr])||(label_visited[pssize*(N*(S_j-1)+S_vr)+psr][pssize*(N*(S_i-1)+S_vl)+psl])) continue;
                            if ((script[S_i-1][S_vl]==N*N)||(script[S_j-1][S_vr]==N*N)) continue;
                            int Iscon = Isconj(sym_index);
                            int matele_Sr = script[S_j-1][S_vr]+1; int matele_Sl = script[S_i-1][S_vl]+1;
                            if((S_i==S_j)&&(S_vr==S_vl)&&(psr==psl))
                            {
                                irowA.push_back(pssize*(matele_Sl-1)+psl+1); icolA.push_back(pssize*(matele_Sr-1)+psr+1);
                                valA.push_back(std::real(Avalue));
                            }
                            else
                            {
                                irowA.push_back(pssize*(matele_Sl-1)+psl+1); icolA.push_back(pssize*(matele_Sr-1)+psr+1);
                                std::complex<double> Avaluesym =(Iscon)?(std::conj(Avalue)):(Avalue);
                                Avaluesym = Avaluesym * sym_phase(psl, psr, sym_index, holespin);
                                valA.push_back(Avaluesym);
                                irowA.push_back(pssize*(matele_Sr-1)+psr+1);icolA.push_back(pssize*(matele_Sl-1)+psl+1);
                                valA.push_back(std::conj(Avaluesym));
                            }
                            label_visited[pssize*(N*(S_i-1)+S_vl)+psl][pssize*(N*(S_j-1)+S_vr)+psr] = 1;
                            label_visited[pssize*(N*(S_j-1)+S_vr)+psr][pssize*(N*(S_i-1)+S_vl)+psl] = 1;
                        }
                    }
                    
                }
                std::cout<<"finishA"<<vr<<"_"<<vl<<std::endl;
            }
        }
        }
        }
        write_sparse_mat("A.dat", irowA, icolA, valA);
    }

    void Measure::measureHt()
    {
        auto N = Nx * Ny;
        //int Nvor =(Nx - 1)* (Ny - 1);
        auto lattice = squareLattice(Nx,Ny);
        int sym_num = (Nx == Ny)? (7):(3);
        if (Ifsym==0) sym_num = 0 ;
        std::vector<int>  irowHt, icolHt;
        std::vector<std::complex<double>>  valHt;  
        auto ampo = AutoMPO(sitesnew);    
        for(auto bnd : lattice)
        {
            ampo += -t,"Cdagup",bnd.s1,"Cup",bnd.s2;
            ampo += -t,"Cdagup",bnd.s2,"Cup",bnd.s1;
            ampo += -sigmatj*t,"Cdagdn",bnd.s1,"Cdn",bnd.s2;
            ampo += -sigmatj*t,"Cdagdn",bnd.s2,"Cdn",bnd.s1;
        }
        auto Ht = toMPO(ampo);
        std::vector<std::vector<bool>> label_visited((pssize*N)*N,std::vector<bool>((pssize*N)*N));
        for (int j = 0; j < (pssize*N)*N;j++)
        for(int i = 0; i < (pssize*N)*N; i++)
            label_visited[i][j] = 0;
        for (int psr=0; psr< pssize; psr++){
        for (int psl=0; psl< pssize; psl++){
        for (int vr = 0; vr < N; vr++){
            for (int vl = 0; vl < N; vl++){

                for (int i = 1; i <= N; i++){
                    for (int j = 1; j <= N; j++)
                    {
                        int xi = (i-1)/Ny, yi=(i-1)%Ny, xj=(j-1)/Ny, yj=(j-1)%Ny, xvr = (vr)/Ny, yvr=(vr)%Ny, xvl=(vl)/Ny, yvl=(vl)%Ny;
                        bool exctest = 0;bool dicrectest= 0; int c_i=0 , c_j=0;
                        if (Ifexc==0) {
                            if((i==j)&&(std::abs(xvr-xvl)+std::abs(yvr-yvl)==1)) {exctest = 1;c_j= vr+1; c_i= vl+1;}
                            if((vl==vr)&&(std::abs(xj-xi)+std::abs(yj-yi)==1)) {exctest = 1;c_j= j; c_i= i;}
                            if((i==vr+1)&&(std::abs(xj-xvl)+std::abs(yj-yvl)==1)) {exctest = 1;c_j= j; c_i= vl+1;}
                            if((j==vl+1)&&(std::abs(xvr-xi)+std::abs(yvr-yi)==1)) {exctest = 1;c_j= vr+1; c_i= i;}
                            bool dicrectest= (((i==j)&&(vr==vl)) || ((i==vr+1)&&(j==vl+1)));
                            if((!exctest)&&(!dicrectest)) continue;
                        } 
                        if ((label_visited[pssize*(N*(i-1)+vl)+psl][pssize*(N*(j-1)+vr)+psr])||(label_visited[pssize*(N*(j-1)+vr)+psr][pssize*(N*(i-1)+vl)+psl])) continue;
                        if ((script[i-1][vl]==N*N)||(script[j-1][vr]==N*N)) continue;
                        int matele_r = script[j-1][vr]+1; int matele_l = script[i-1][vl]+1;
                        std::complex<double> Htvalue; 
                        if ((Ifexc==0)&&(exctest==1)){
                            auto phidag = dag(ctilde_array_psl[pssize*(matele_l-1)+psl]);
                            auto psi = ctilde_array_psl[pssize*(matele_r-1)+psr];
                            auto Ajdagup = op(sitesnew,"Adagup",c_j);
                            auto Aiup = (+t)*op(sitesnew,"Aup",c_i);
                            auto Ajdagdn = op(sitesnew,"Adagdn",c_j);
                            auto Aidn = (sigmatj*t)*op(sitesnew,"Adn",c_i);
                            auto Mup = psi(1)*phidag(1);
                            auto Mdn = psi(1)*phidag(1);
                            //std::cout<<"success1"<<std::endl;
                            if(c_i == 1)
                            {
                                Mup = op(sitesnew,"F",1)* psi(1); Mup.noPrime(); Mup *= Aiup; Mup.noPrime(); Mup*= phidag(1);
                                Mdn = Aidn * psi(1); Mdn.noPrime(); Mdn*= phidag(1);
                            }
                            if(c_j == 1)
                            {
                                Mup = Ajdagup *psi(1); Mup.noPrime();  Mup*= phidag(1);
                                Mdn = Ajdagdn *psi(1); Mdn.noPrime();  Mdn *= op(sitesnew,"F",1); Mdn.noPrime(); Mdn*= phidag(1);
                            }
                            //only t-J model can have no distiction of the formula when i<j or i>j. We use the formula when i < j.
                            for (int k = 2; k <= N; k++)
                            {
                                Mup*=psi(k);
                                Mdn*=psi(k);
                                if(k==c_i) {
                                    Mup *= op(sitesnew,"F",k); Mup.noPrime(); Mup *= Aiup; Mup.noPrime(); Mup*= phidag(k);
                                    Mdn *= Aidn; Mdn.noPrime(); Mdn*= phidag(k);
                                }
                                else if((k>std::min(c_i,c_j))&&(k<std::max(c_j,c_i)))
                                {
                                    Mup *= op(sitesnew,"F",k); Mup.noPrime(); Mup*= phidag(k);
                                    Mdn *= op(sitesnew,"F",k); Mdn.noPrime(); Mdn*= phidag(k); 
                                    //std::cout<<k<<"success"<<std::endl;
                                }
                                else if(k==c_j) {
                                    Mup *= Ajdagup; Mup.noPrime(); Mup*= phidag(k);
                                    Mdn *= Ajdagdn; Mdn.noPrime(); Mdn *= op(sitesnew,"F",k); Mdn.noPrime(); Mdn*= phidag(k);
                                    //std::cout<<k<<"success"<<std::endl;
                                }
                                else
                                {
                                    Mup*= phidag(k);
                                    Mdn*= phidag(k);
                                    //std::cout<<k<<"success"<<std::endl;
                                }
                            }
                            
                            Htvalue = eltC(Mup) +eltC(Mdn); 
                        }
                        else if ((Ifexc==0)&&(dicrectest==1)&&(holenum>0))
                        Htvalue = innerC(ctilde_array_psl[pssize*(matele_l-1)+psl],Ht,ctilde_array_psl[pssize*(matele_r-1)+psr]);
                        else
                        {
                        Htvalue = innerC(ctilde_array_psl[pssize*(matele_l-1)+psl],Ht,ctilde_array_psl[pssize*(matele_r-1)+psr]);
                        }
                        if(std::abs(Htvalue)<1e-15) Htvalue=0;
                        for (int sym_index = 0; sym_index < sym_num + 1; sym_index++){
                            int S_i=sym_ope(i,sym_index),S_j=sym_ope(j,sym_index),S_vl=sym_ope(vl+1,sym_index)-1,S_vr=sym_ope(vr+1,sym_index)-1;
                            if ((label_visited[pssize*(N*(S_i-1)+S_vl)+psl][pssize*(N*(S_j-1)+S_vr)+psr])||(label_visited[pssize*(N*(S_j-1)+S_vr)+psr][pssize*(N*(S_i-1)+S_vl)+psl])) continue;
                            if ((script[S_i-1][S_vl]==N*N)||(script[S_j-1][S_vr]==N*N)) continue;
                            int Iscon = Isconj(sym_index);
                            int matele_Sr = script[S_j-1][S_vr]+1; int matele_Sl = script[S_i-1][S_vl]+1;
                            if((S_i==S_j)&&(S_vr==S_vl)&&(psr==psl))
                            {
                                irowHt.push_back(pssize*(matele_Sl-1)+psl+1); icolHt.push_back(pssize*(matele_Sr-1)+psr+1);
                                valHt.push_back(std::real(Htvalue));
                            }
                            else
                            {
                                irowHt.push_back(pssize*(matele_Sl-1)+psl+1); icolHt.push_back(pssize*(matele_Sr-1)+psr+1);
                                std::complex<double> Htvaluesym =(Iscon)?(std::conj(Htvalue)):(Htvalue);
                                Htvaluesym = Htvaluesym * sym_phase(psl, psr, sym_index, holespin);
                                valHt.push_back(Htvaluesym);
                                irowHt.push_back(pssize*(matele_Sr-1)+psr+1);icolHt.push_back(pssize*(matele_Sl-1)+psl+1);
                                valHt.push_back(std::conj(Htvaluesym));
                            }
                            label_visited[pssize*(N*(S_i-1)+S_vl)+psl][pssize*(N*(S_j-1)+S_vr)+psr] = 1;
                            label_visited[pssize*(N*(S_j-1)+S_vr)+psr][pssize*(N*(S_i-1)+S_vl)+psl] = 1;
                        }
                    }
                    std::cout<<"finishHt"<<vr<<"_"<<vl<<std::endl;
                }
            }
        }
        }
        }
        write_sparse_mat("Hteff.dat", irowHt, icolHt, valHt);
    }

    void Measure::measureHJ()
    {
        auto N = Nx * Ny;
        //int Nvor =(Nx - 1)* (Ny - 1);
        int sym_num = (Nx == Ny)? (7):(3);
        std::vector<int>  irowHJ, icolHJ;
        std::vector<std::complex<double>>  valHJ;
        if (Ifsym==0) sym_num = 0 ;
        auto lattice = squareLattice(Nx,Ny);
        auto ampo = AutoMPO(sitesnew);        
        for(auto bnd : lattice)
        {
            ampo +=  0.5*J,"S+",bnd.s1,"S-",bnd.s2;
            ampo +=  0.5*J,"S-",bnd.s1,"S+",bnd.s2;
            ampo +=      J,"Sz",bnd.s1,"Sz",bnd.s2;
            ampo +=-0.25*J,"Ntot",bnd.s1,"Ntot",bnd.s2;
        }
        auto HJ = toMPO(ampo);
        //auto HJ = op(sitesnew,"Sz",1);
        std::vector<std::vector<bool>> label_visited((pssize*N)*N,std::vector<bool>((pssize*N)*N));
        for (int j = 0; j < (pssize*N)*N;j++)
        for(int i = 0; i < (pssize*N)*N; i++)
            label_visited[i][j] = 0;
        for (int psr=0; psr< pssize; psr++){
        for (int psl=0; psl< pssize; psl++){
        for (int vr = 0; vr < N; vr++){
            for (int vl = 0; vl < N; vl++){

                for (int i = 1; i <= N; i++){
                    for (int j = i; j <= N; j++)
                    {
                        if (Ifexc==0) {
                            bool exctest= (((i==j)&&(vr==vl)) || ((i==vr+1)&&(j==vl+1)));
                            if(!exctest) continue;
                        } 
                        if ((label_visited[pssize*(N*(i-1)+vl)+psl][pssize*(N*(j-1)+vr)+psr])||(label_visited[pssize*(N*(j-1)+vr)+psr][pssize*(N*(i-1)+vl)+psl])) continue;
                        if ((script[i-1][vl]==N*N)||(script[j-1][vr]==N*N)) continue;
                        int matele_r = script[j-1][vr]+1; int matele_l = script[i-1][vl]+1;
                        std::complex<double> HJvalue = innerC(ctilde_array_psl[pssize*(matele_l-1)+psl],HJ,ctilde_array_psl[pssize*(matele_r-1)+psr]);
                        if(std::abs(HJvalue)<1e-15) HJvalue=0;
                        for (int sym_index = 0; sym_index < sym_num + 1; sym_index++){
                            int S_i=sym_ope(i,sym_index),S_j=sym_ope(j,sym_index),S_vl=sym_ope(vl+1,sym_index)-1,S_vr=sym_ope(vr+1,sym_index)-1;
                            if ((label_visited[pssize*(N*(S_i-1)+S_vl)+psl][pssize*(N*(S_j-1)+S_vr)+psr])||(label_visited[pssize*(N*(S_j-1)+S_vr)+psr][pssize*(N*(S_i-1)+S_vl)+psl])) continue;
                            if ((script[S_i-1][S_vl]==N*N)||(script[S_j-1][S_vr]==N*N)) continue;
                            int Iscon = Isconj(sym_index);
                            int matele_Sr = script[S_j-1][S_vr]+1; int matele_Sl = script[S_i-1][S_vl]+1;
                            if((S_i==S_j)&&(S_vr==S_vl)&&(psr==psl))
                            {
                                irowHJ.push_back(pssize*(matele_Sl-1)+psl+1); icolHJ.push_back(pssize*(matele_Sr-1)+psr+1);
                                valHJ.push_back(std::real(HJvalue));
                            }
                            else
                            {
                                irowHJ.push_back(pssize*(matele_Sl-1)+psl+1); icolHJ.push_back(pssize*(matele_Sr-1)+psr+1);
                                std::complex<double> HJvaluesym =(Iscon)?(std::conj(HJvalue)):(HJvalue);
                                HJvaluesym = HJvaluesym * sym_phase(psl, psr, sym_index, holespin);
                                valHJ.push_back(HJvaluesym);
                                irowHJ.push_back(pssize*(matele_Sr-1)+psr+1);icolHJ.push_back(pssize*(matele_Sl-1)+psl+1);
                                valHJ.push_back(std::conj(HJvaluesym));
                            }
                            label_visited[pssize*(N*(S_i-1)+S_vl)+psl][pssize*(N*(S_j-1)+S_vr)+psr] = 1;
                            label_visited[pssize*(N*(S_j-1)+S_vr)+psr][pssize*(N*(S_i-1)+S_vl)+psl] = 1;
                        }
                    }
                    std::cout<<"finishHJ"<<vr<<"_"<<vl<<std::endl;
                }
            }
        }
        }
        }
        write_sparse_mat("HJeff.dat", irowHJ, icolHJ, valHJ);
    }

    void Measure::barecbasis(int site_i, int pssign, const itensor::MPS& phi, itensor::MPS& psi) {
        auto N = Nx * Ny;
        auto lattice = squareLattice(Nx,Ny);
        psi = phi;
        
        if(pssign != 0){
        for(int j = 1; j <= N; j++)
        {
            if(j==site_i) continue;
            psi.position(j);
            double theta = 0.0;
            theta = pssign * get_theta(site_i, j);
            auto psop = std::complex<double>(std::cos(theta) - 1, std::sin(theta))*op(sitesold,"Ndn",j);
            psop += op(sitesold,"Id",j);
            auto newpsi = psop * psi(j);
            newpsi.noPrime();
            psi.set(j,newpsi);
        }
        }
        psi = removeQNs(psi);
        psi.position(site_i);

        if (site_i==1) sitesnew = siteInds(psi);
        auto ania = op(sitesnew,"Aup",site_i);
        if(holespin == 1) ania = op(sitesnew,"Adn",site_i);
        auto newpsi = ania * psi(site_i);
        newpsi.noPrime();
        psi.set(site_i,newpsi);            

        for (int i = site_i - 1 + holespin; i >=1;i--)
        {
            psi.position(i);
            auto jordan = op(sitesnew,"F",i);
            auto newpsi = jordan * psi(i);
            newpsi.noPrime();
            psi.set(i,newpsi);   
        }
        std::cout<<"finishbarec"<<site_i<<std::endl;

    }

    void Measure::measureZi()
    {
        auto N = Nx * Ny;
        int Nvor =(Nx - 1)* (Ny - 1);
        int sym_num = (Nx == Ny)? (7):(3);
        std::vector<int>  irowZi, icolZi;
        std::vector<std::complex<double>>  valZi;
        if (Ifsym==0) sym_num = 0 ;
        //sym_num = 0;
        std::vector<std::string> PST_Zi;
        PST_Zi.push_back("0");
        std::vector<itensor::MPS> barec_array;
        for (int i = 1; i <= N ; i++)
        {
            for (int psl = 0; psl < (int)PST_Zi.size(); psl ++)
            {
            MPS psil(sitesold);
            barecbasis(i,get_pssign(PST_Zi[psl],0),phi0,psil);
            barec_array.push_back(psil);
            }
        }

        for (int psl = 0; psl < (int)PST_Zi.size(); psl++){
            std::vector<std::vector<bool>> label_visited(N,std::vector<bool>(N*Nvor));
            for (int j = 0; j < N*Nvor;j++)
                for(int i = 0; i < N; i++)
                    label_visited[i][j] = 0;
            for (int vr = 0 ;vr < Nvor; vr++){

            for (int i = 1; i <= N; i++)
            {   
                for (int j = 1; j <= N; j++)
                {   
                    //if ((Ifexc==0)&&(i!=j)) continue;
                    if (label_visited[i-1][Nvor*(j-1)+vr]) continue;
                        if (script[j-1][vr]==N*Nvor) continue;
                        int matele_r = script[j-1][vr]+1;
                    std::complex<double> Zivalue = innerC(barec_array[(i-1)*(int)PST_Zi.size()+psl],ctilde_array_psl[matele_r-1]);
                    if(std::abs(Zivalue)<1e-15) Zivalue=0;    
                    for (int sym_index = 0; sym_index < sym_num + 1; sym_index++){
                        int S_i=sym_ope(i,sym_index),S_j=sym_ope(j,sym_index),S_vr=sym_opevox(vr,sym_index);
                        if (label_visited[S_i-1][Nvor*(S_j-1)+S_vr]) continue;
                        if (script[S_j-1][S_vr]==N*Nvor) continue;
                        int matele_Sr = script[S_j-1][S_vr]+1;
                        int Iscon = Isconj(sym_index);
                        std::complex<double> Zivaluesym =(Iscon)?(std::conj(Zivalue)):(Zivalue);
                        Zivaluesym = Zivaluesym * sym_phase(get_pssign(PST_Zi[psl], 0), get_pssign(PST_t[0], 0), sym_index, holespin);
                        irowZi.push_back(S_i * (int)PST_Zi.size() + psl); icolZi.push_back(matele_Sr);
                        valZi.push_back(Zivaluesym);
                        label_visited[S_i-1][Nvor*(S_j-1)+S_vr] = 1;                        
                    }
                }
                std::cout<<"finishZi"<<i<<"_"<<vr<<std::endl;
            }
        } 
        }
        write_sparse_mat("Zi.dat", irowZi, icolZi, valZi);  
    }

    void Measure::measurenh()
    {
        auto N = Nx * Ny;
        //int Nvor =(Nx - 1)* (Ny - 1);
        int sym_num = (Nx == Ny)? (7):(3);
        std::vector<int>  irownh, icolnh , inumhole;
        std::vector<std::complex<double>>  valnh;
        if (Ifsym==0) sym_num = 0 ;
        //sym_num = 0;
        std::vector<std::vector<std::vector<bool>>> label_visited((pssize*N)*N,std::vector<std::vector<bool>>((pssize*N)*N,std::vector<bool>(N)));
        for (int j = 0; j < (pssize*N)*N;j++)
            for(int i = 0; i < (pssize*N)*N; i++)
                for(int k = 0; k < N; k++)
                    label_visited[i][j][k] = 0;
        for (int psr=0; psr< pssize; psr++){
        for (int psl=0; psl< pssize; psl++){
        for (int vl = 0; vl < N; vl++){
        for (int vr = 0; vr < N; vr++){
            for (int h = 1 ;h <= N ;h++)
            {
                auto nhole_h = (-1)*op(sitesnew,"Ntot",h);
                nhole_h += op(sitesnew,"Id",h);

            for (int i = 1; i <= N; i++)
            {
                for (int j = 1; j <= N; j++)
                {   
                    //if ((Ifexc==0)&&(i!=j)) continue;
                    if ((label_visited[pssize*(N*(i-1)+vl)+psl][pssize*(N*(j-1)+vr)+psr][h-1])||(label_visited[pssize*(N*(j-1)+vr)+psr][pssize*(N*(i-1)+vl)+psl][h-1])) continue;
                    if ((script[i-1][vl]==N*N)||(script[j-1][vr]==N*N)) continue;
                    int matele_r = script[j-1][vr]+1; int matele_l = script[i-1][vl]+1;
                    MPS nhstate = ctilde_array_psl[pssize*(matele_r-1)+psr];
                    auto newstate = nhole_h * nhstate(h);
                    newstate.noPrime();
                    nhstate.set(h,newstate);
                    std::complex<double> nhvalue = innerC(ctilde_array_psl[pssize*(matele_l-1)+psl],nhstate);
                    if(std::abs(nhvalue)<1e-15) nhvalue=0;    
                    for (int sym_index = 0; sym_index < sym_num + 1; sym_index++){
                        int S_i=sym_ope(i,sym_index),S_j=sym_ope(j,sym_index),S_h=sym_ope(h,sym_index),S_vl=sym_ope(vl+1,sym_index)-1,S_vr=sym_ope(vr+1,sym_index)-1;
                        if ((label_visited[pssize*(N*(S_i-1)+S_vl)+psl][pssize*(N*(S_j-1)+S_vr)+psr][S_h-1])||(label_visited[pssize*(N*(S_j-1)+S_vr)+psr][pssize*(N*(S_i-1)+S_vl)+psl][S_h-1])) continue;
                        if ((script[S_i-1][S_vl]==N*N)||(script[S_j-1][S_vr]==N*N)) continue;
                        int matele_Sr = script[S_j-1][S_vr]+1; int matele_Sl = script[S_i-1][S_vl]+1;
                        int Iscon = Isconj(sym_index);
                        std::complex<double> nhvaluesym =(Iscon)?(std::conj(nhvalue)):(nhvalue);
                        nhvaluesym = nhvaluesym * sym_phase(psl, psr, sym_index, holespin);
                        irownh.push_back(pssize*(matele_l-1)+psl); icolnh.push_back(pssize*(matele_r-1)+psr); inumhole.push_back(S_h);
                        if((S_i == S_j)&&(S_vr==S_vl)&&(psr==psl)) valnh.push_back(std::real(nhvaluesym));
                        else
                        {
                            valnh.push_back(nhvaluesym);
                            irownh.push_back(pssize*(matele_r-1)+psr); icolnh.push_back(pssize*(matele_l-1)+psl); inumhole.push_back(S_h);
                            valnh.push_back(std::conj(nhvaluesym));
                        }
                            label_visited[pssize*(N*(S_i-1)+S_vl)+psl][pssize*(N*(S_j-1)+S_vr)+psr][S_h-1] = 1;
                            label_visited[pssize*(N*(S_j-1)+S_vr)+psr][pssize*(N*(S_i-1)+S_vl)+psl][S_h-1] = 1;                       
                    }
                }
            }
            std::cout<<"finishnh"<<h<<"_"<<vl<<"_"<<vr<<"_"<<std::endl;
            }
        } 
        }
        }
        }
        std::ofstream nhfile;
        nhfile.open("nh.dat");
        for (int i = 0; i< (int) irownh.size();i++)
        nhfile << irownh[i]  << "\t" << icolnh[i]  << "\t" << inumhole[i]  << "\t" << valnh[i].real() << std::showpos << valnh[i].imag() << "i"<<std::endl;
        nhfile << std::endl;
        nhfile.close();  
    }

    void Measure::measurePnh()
    {
        auto N = Nx * Ny;
        //int Nvor =(Nx - 1)* (Ny - 1);
        std::vector<int>  irownh, icolnh , inumhole;
        std::vector<std::complex<double>>  valnh;
        int sym_num = 0;
        int Pj = 6, Pvr = 6, Ppsr=0;
        for (int psr=0; psr< pssize; psr++){
            if(psr!=Ppsr) continue;
        for (int psl=0; psl< pssize; psl++){
            if(psl!=Ppsr) continue;
        for (int vl = 0; vl < N; vl++){
            if(vl!=Pvr) continue;
        for (int vr = 0; vr < N; vr++){
            if(vr!=Pvr) continue;
            for (int h = 1 ;h <= N ;h++)
            {
                auto nhole_h = (-1)*op(sitesnew,"Ntot",h);
                nhole_h += op(sitesnew,"Id",h);

            for (int i = 1; i <= N; i++)
            {
                if(i!=Pj) continue;
                for (int j = 1; j <= N; j++)
                {
                    if(j!=Pj) continue;   
                    //if ((Ifexc==0)&&(i!=j)) continue;
                    if ((script[i-1][vl]==N*N)||(script[j-1][vr]==N*N)) continue;
                    int matele_r = script[j-1][vr]+1; int matele_l = script[i-1][vl]+1;
                    MPS nhstate = ctilde_array_psl[pssize*(matele_r-1)+psr];
                    auto newstate = nhole_h * nhstate(h);
                    newstate.noPrime();
                    nhstate.set(h,newstate);
                    std::complex<double> nhvalue = innerC(ctilde_array_psl[pssize*(matele_l-1)+psl],nhstate);
                    if(std::abs(nhvalue)<1e-15) nhvalue=0;    
                    for (int sym_index = 0; sym_index < sym_num + 1; sym_index++){
                        int S_i=sym_ope(i,sym_index),S_j=sym_ope(j,sym_index),S_h=sym_ope(h,sym_index),S_vl=sym_ope(vl+1,sym_index)-1,S_vr=sym_ope(vr+1,sym_index)-1;
                        if ((script[S_i-1][S_vl]==N*N)||(script[S_j-1][S_vr]==N*N)) continue;
                        int matele_Sr = script[S_j-1][S_vr]+1; int matele_Sl = script[S_i-1][S_vl]+1;
                        int Iscon = Isconj(sym_index);
                        std::complex<double> nhvaluesym =(Iscon)?(std::conj(nhvalue)):(nhvalue);
                        nhvaluesym = nhvaluesym * sym_phase(psl, psr, sym_index, holespin);
                        irownh.push_back(pssize*(matele_l-1)+psl); icolnh.push_back(pssize*(matele_r-1)+psr); inumhole.push_back(S_h);
                        if((S_i == S_j)&&(S_vr==S_vl)&&(psr==psl)) valnh.push_back(std::real(nhvaluesym));
                        else
                        {
                            valnh.push_back(nhvaluesym);
                            irownh.push_back(pssize*(matele_r-1)+psr); icolnh.push_back(pssize*(matele_l-1)+psl); inumhole.push_back(S_h);
                            valnh.push_back(std::conj(nhvaluesym));
                        }                     
                    }
                }
            }
            std::cout<<"finishPnh"<<h<<"_"<<vl<<"_"<<vr<<"_"<<std::endl;
            }
        } 
        }
        }
        }
        std::ofstream nhfile;
        nhfile.open("Pnh.dat");
        for (int i = 0; i< (int) irownh.size();i++)
        nhfile << irownh[i]  << "\t" << icolnh[i]  << "\t" << inumhole[i]  << "\t" << valnh[i].real() << std::showpos << valnh[i].imag() << "i"<<std::endl;
        nhfile << std::endl;
        nhfile.close();  
    }

    void Measure::measurePJs()
    {
        auto N = Nx * Ny;
        std::vector<int>  irowHJ, icolHJ;
        std::vector<std::complex<double>>  valHJ;
        int Pj = 6, Pvr=26 , Ppsr=0;
        auto lattice = squareLattice(Nx,Ny);  
        MPS proj = ctilde_array_psl[0];
        std::cout<<norm(proj);
        for(auto bnd : lattice)
        {
            if((bnd.s1==Pj)||(bnd.s1==Pvr+1)) continue;
            if((bnd.s2==Pj)||(bnd.s2==Pvr+1)) continue;
            int i= std::min(bnd.s1, bnd.s2);
            int j= std::max(bnd.s1, bnd.s2);
            auto op_i = J*op(sitesnew,"S+",i);
            auto op_j = op(sitesnew,"S-",j);
            auto dagproj = dag(proj);
            auto C = dagproj(1)*proj(1);
            if(i==1)
            {
                C = op_i * proj(1);
                C.noPrime();
                C *= dagproj(1); 
            }
            for (int k=2 ; k<=N; k++)
            {
                C *= proj(k);
                if(k==j) {C *= op_j; C.noPrime();}
                if(k==i) {C *=op_i; C.noPrime();}
                C *= dagproj(k);
            } 
            irowHJ.push_back(i);icolHJ.push_back(j);
            valHJ.push_back((-1)*std::imag(eltC(C)));
        }
        write_sparse_mat("PJs.dat", irowHJ, icolHJ, valHJ);
    }

    //sym_index: 0 I; 1 Px; 2 Py; 3 Parity; 4 C41; 5 C43; 6 Pxy; 7 Pyx;  Px means two points are symmetric along y axis.
    int Measure::sym_ope(int h, int sym_index){
        static int N = Nx * Ny;
        switch(sym_index){
            case 0 :
                return h;
            case 1 :
                return N - Ny +2 + 2*((h - 1)% Ny) - h;
            case 2 :
                return Ny - 1 -2 * ((h - 1)% Ny) + h;
            case 3 :
                return N - h + 1;
            case 4 :
                return N - (-(int)(( h - 1) /Ny) + Ny* ( ( h - 1) % Ny) + Ny) + 1; 
            case 5 :
                return -(int)(( h - 1) /Ny) + Ny* ( ( h - 1) % Ny) + Ny;
            case 6 :
                return Ny * ((h - 1)% Ny) + (int)(( h - 1) /Ny) + 1;
            case 7 :
                return N - (Ny * ((h - 1)% Ny) + (int)(( h - 1) /Ny)  ) ;
            default :
                return h;
        }
    }

    int Measure::sym_opevox(int v, int sym_index){
        static int lxv = Nx - 1, lyv = Ny - 1, Nv = lxv*lyv;
        switch(sym_index){
            case 0 :
                return v;
            case 1 :
                return v + lxv - 2 * (v % lxv) - 1;
            case 2 :
                return Nv - v + 2 * (v % lxv) - lxv;
            case 3 :
                return Nv - v - 1;
            case 4 :
                return lxv * (1 + v % lxv) - 1 - v / lxv;
            case 5 :
                return Nv + v / lxv - lxv * (1 + v % lxv);
            case 6 :
                return v / lxv + (v % lxv) * lxv;
            case 7 :
                return Nv - 1 - v / lxv - (v % lxv) * lxv;
            default :
                return v;
        }
    }

    bool Measure::Isconj(unsigned sym_index){
        switch(sym_index){
            case 0 :
                return 0;
            case 1 :
                return 1;
            case 2 :
                return 1;
            case 3 :
                return 0;
            case 4 :
                return 0;
            case 5 :
                return 0;
            case 6 :
                return 1;
            case 7 :
                return 1;
            default :
                return 0;
        }
    }    

    //sym_index: 0 I; 1 Px; 2 Py; 3 Parity; 4 C41; 5 C43; 6 Pxy; 7 Pyx;
    std::complex<double> Measure::sym_phase(int m, int n, unsigned sym_index, unsigned hs){
        static int N = Nx * Ny; 
        static const double pi = 3.141592653589793 ;
        double theta;
        int psl1 = get_pssign(PST_t[m], 0), psl2= get_pssign(PST_t[m], 1);
        int psr1 = get_pssign(PST_t[n], 0), psr2= get_pssign(PST_t[n], 1);
        int dnspinnum;
        dnspinnum=holenum/2;
        switch(sym_index){
            case 0 :
                theta = 0;
                break;
            case 1 :
                theta = (psr1- psl1) * pi * (N / 2 -dnspinnum) + (psr2 - psl2) * pi * (N / 2 -dnspinnum - 1);
                break;
            case 2 :
                theta = 0;
                break;
            case 3 :
                theta =  (psr2 - psl2) * pi - (psr1 + psr2 - psl1 - psl2) * pi * (N / 2 -dnspinnum);
                break;
            case 4 :
                theta = - (psr2 - psl2) * pi / 2 +  (N / 2 -dnspinnum) * (psr1 + psr2 - psl1 - psl2) * pi / 2;
                break;
            case 5 :
                theta = (psr2 - psl2) * pi / 2 -  (N / 2 -dnspinnum) * (psr1 + psr2 - psl1 - psl2) * pi / 2;
                break;
            case 6 :
                theta =  - (psr1- psl1) * (N / 2 -dnspinnum) * pi / 2 - (psr2 - psl2) * (N / 2 -dnspinnum - 1) * pi / 2;
                break;
            case 7 :
                theta =  (psr1- psl1) * (N / 2 -dnspinnum) * pi / 2 + (psr2 - psl2) * (N / 2 -dnspinnum - 1) * pi / 2;
                break;
            default :
                theta = 0;
                break;
        }
        return std::complex<double>(std::cos(theta),std::sin(theta));
    }

    void Measure::coutbasis()
    {
        auto f = h5_open("basis.h5",'w');
        std::string basisname = "basis";
        for (int i = 0; i< (int)ctilde_array_psl.size() ;i++)
        {
            std::string basisnumnew = basisname + std::to_string(i);
            h5_write(f,basisnumnew,ctilde_array_psl[i]);
        }
        close(f);
    }

    /*
    void Measure::coutdata()
    {
        if(IfA == 1) write_sparse_mat("A.dat", irowA, icolA, valA);
        if(IfHt == 1) write_sparse_mat("Hteff.dat", irowHt, icolHt, valHt);
        if(IfHJ == 1) write_sparse_mat("HJeff.dat", irowHJ, icolHJ, valHJ); 
        if(IfZi == 1) write_sparse_mat("Zi.dat", irowZi, icolZi, valZi);       
    }*/

    void Measure::write_sparse_mat(std::string filename, std::vector<int> &row, std::vector<int> &col, std::vector<std::complex<double>> &data)
    {
        std::ofstream afile;
        afile.open(filename);
        for (size_t i = 0; i < col.size(); i++)
            afile << row[i]  << "\t" << col[i]  << "\t" << data[i].real() << std::showpos << data[i].imag() << "i"<<std::endl;
        afile.close();
    }


#endif //_Measure_H_
