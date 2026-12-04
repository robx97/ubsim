#ifndef RADCORR_NONCOLLINEAR_PHOTON_H
#define RADCORR_NONCOLLINEAR_PHOTON_H
#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "TRandom3.h"
#include "TMath.h"
namespace evgen {
namespace radcorr {
inline bool SampleNoncollinearPhoton(
                                     double eTree,
                                     double mLepton,
                                     double deltaE,
                                     double minAngleRad,
                                     TRandom3& rng,
                                     double& x,
                                     double& eta
                                     ) {
    const double eGammaMax = eTree - mLepton;
    
    if (!std::isfinite(eTree) || !std::isfinite(mLepton) ||
        !std::isfinite(deltaE) || !std::isfinite(minAngleRad) ||
        mLepton <= 0.0 || deltaE <= 0.0 ||
        eGammaMax <= deltaE ||
        minAngleRad < 0.0 ||
        minAngleRad >= TMath::Pi()) {
        
        return false;
    }
    
    // Sample from 1/Egamma.
    const double eGamma =
    deltaE * std::exp(
                      rng.Uniform() *
                      std::log(eGammaMax / deltaE)
                      );
    
    x = 1.0 - eGamma / eTree;
    const double inv_gamma = mLepton / (eTree * x);
    const double inv_gamma_sq = inv_gamma * inv_gamma;
    const double pi_sq = TMath::Pi() * TMath::Pi();
    const double min_sq = minAngleRad * minAngleRad;
    // Survival function S(theta) = a^2 / (theta^2 + a^2).
    const double s_min = inv_gamma_sq / (min_sq + inv_gamma_sq);
    const double s_max = inv_gamma_sq / (pi_sq + inv_gamma_sq);
    const double survival = s_max + rng.Uniform() * (s_min - s_max);
    const double theta_sq = inv_gamma_sq * (1.0 / survival - 1.0);
    const double openingAngle = std::max(minAngleRad,
        std::min(TMath::Pi(), std::sqrt(std::max(0.0, theta_sq))));

    eta = openingAngle * eTree / mLepton;
    
    return true;
}
class NoncollinearPhoton {
    struct Point { double q,r; };
    std::map<double,std::vector<Point>> curves_;
    static double missing(){ return std::numeric_limits<double>::quiet_NaN(); }
    static double floorRatio(double r, unsigned& flags) {
        if(r<0.) { flags|=4; return 0.; }
        return r;
    }
    static double lookup(const std::vector<Point>& v,double q,bool extrapolate,unsigned& flags){
        auto hi=std::lower_bound(v.begin(),v.end(),q,[](const Point& p,double x){return p.q<x;});
        if(hi!=v.end() && hi->q==q) return hi->r;
        if(hi==v.begin() || hi==v.end()) {
            flags|=1;
            if(!extrapolate) return missing();
            hi=(hi==v.begin())?v.begin()+1:v.end()-1;
        }
        auto lo=hi-1; double t=(q-lo->q)/(hi->q-lo->q);
        return floorRatio(lo->r+t*(hi->r-lo->r),flags);
    }
public:
    explicit NoncollinearPhoton(const std::string& filename,double deltaMeV=20.,double angleDeg=20.){
        std::ifstream f(filename); if(!f) throw std::runtime_error("Cannot open "+filename);
        std::string line; if(!std::getline(f,line)) throw std::runtime_error("Empty table");
        std::istringstream meta(line); std::string hash,version,pdg,delta,angle,extra;
        if(!(meta>>hash>>version>>pdg>>delta>>angle)||hash!="#"||version!="radcorr_v1"||pdg!="PDG=14"||delta.find("DeltaE_MeV=")!=0||angle.find("min_angle_deg=")!=0||std::abs(std::stod(delta.substr(11))-deltaMeV)>1e-9||std::abs(std::stod(angle.substr(14))-angleDeg)>1e-9) throw std::runtime_error("Table metadata mismatch");
        while(std::getline(f,line)){
            if(line.empty()||line[0]=='#') continue;
            std::istringstream s(line); double e,q,r;
            if(!(s>>e>>q>>r)||(s>>extra)||!std::isfinite(e)||!std::isfinite(q)||!std::isfinite(r)||e<=0||q<0||r<0) throw std::runtime_error("Invalid table row");
            auto& v=curves_[e]; if(!v.empty()&&q<=v.back().q) throw std::runtime_error("Nonincreasing Q2");
            v.push_back({q,r});
        }
        if(curves_.size()<2) throw std::runtime_error("Need at least two energy curves");
        for(const auto& c:curves_) if(c.second.size()<2) throw std::runtime_error("Short curve");
    }
    
    
    // flags: bit 0 = Q2 extrapolation, bit 1 = Enu extrapolation,
    // bit 2 = negative ratio floored to zero. Strict mode retains NaNs for value outside tables.
    double CrossSectionRatio(double enu,double q2,unsigned* diagnostic=nullptr,bool extrapolate=true) const {
        if(!std::isfinite(enu)||!std::isfinite(q2)||enu<=0||q2<0)
            throw std::invalid_argument("Expected finite Enu > 0 and Q2 >= 0");
        unsigned flags=0;
        auto hi=curves_.lower_bound(enu);
        double r;
        if(hi!=curves_.end() && hi->first==enu) {
            r=lookup(hi->second,q2,extrapolate,flags);
        } else {
            if(hi==curves_.begin() || hi==curves_.end()) {
                flags|=2;
                hi=(hi==curves_.begin())?std::next(hi):std::prev(hi);
            }
            auto lo=std::prev(hi); double t=(enu-lo->first)/(hi->first-lo->first);
            double low=lookup(lo->second,q2,extrapolate,flags);
            double high=lookup(hi->second,q2,extrapolate,flags);
            r=floorRatio((1-t)*low+t*high,flags);
            if(!extrapolate && (flags&2)) r=missing();
        }
        if(diagnostic) *diagnostic=flags;
        if(extrapolate && !std::isfinite(r)) throw std::overflow_error("Nonfinite extrapolation result");
        return r;
    }
};
}
}
#endif
