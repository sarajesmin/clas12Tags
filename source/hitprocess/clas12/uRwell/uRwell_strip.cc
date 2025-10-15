//updated for square 10x10 cm^2 μRWELL detector with X/Y strips 
//Sara L. June 2025

// gemc headers
#include "uRwell_strip.h"
#include "Randomize.hh"
#include "G4Poisson.hh"
#include <iostream>
#include <cmath>
#define _USE_MATH_DEFINES

vector<uRwell_strip_found> uRwell_strip::FindStrip(G4ThreeVector xyz , double Edep, uRwellConstants uRwellc, double time)
{
	
	vector<uRwell_strip_found> strip_found;
	vector<uRwell_strip_found> strip_found_temp;
	uRwell_strip_found ClosestStrip;
	
	// int N_strip = Number_of_strip(uRwellc);
	
	int N_el = 1e6 * Edep / uRwellc.w_i;
	
	if (N_el == 0){
		ClosestStrip.numberID = -15000;
		ClosestStrip.weight = 1;
		ClosestStrip.time = -1;
		strip_found.push_back(ClosestStrip);
		return strip_found;
	}
	
	N_el = G4Poisson(N_el * uRwellc.gain);
	
	// strip reference frame
	double x_real = xyz.x();
	double y_real = xyz.y();
	double z_real = xyz.z();
	
	
	double time_dz = fabs(z_real - (-uRwellc.Zhalf)) / uRwellc.v_drift ;
	
	int ClosestStrip_ID = round((y_real)/uRwellc.get_strip_pitch());
	double weight = Weight_td(ClosestStrip_ID, x_real, y_real, z_real, uRwellc);

	// readout time from center of strip to hit location
	double time_toReadout = 0;  
	if (uRwellc.v_eff_readout > 0) {
		double strip_length_toReadout = cal_length(strip_endpoint1, xyz);
		time_toReadout = strip_length_toReadout / uRwellc.v_eff_readout;
	}
	
	double time_strip = time + time_dz + time_toReadout + G4RandGauss::shoot(0., uRwellc.sigma_time);
	ClosestStrip.numberID = ClosestStrip_ID;
	ClosestStrip.weight = weight;
	ClosestStrip.time = time_strip;
	strip_found_temp.push_back(ClosestStrip);
	
	//To look around closest strip
	uRwell_strip_found NextStrip;
	int clus = 1;
	double Nel_left = N_el;
    double renorm = 0;

	while (clus <= uRwellc.nb_sigma) {
        for (int direction : {-1, 1}) {
            int strip_num = ClosestStrip_ID + direction * clus;
            double w = Weight_td(strip_num, x_real, y_real, z_real, uRwellc);
            if (w > 0) {
                NextStrip.numberID = strip_num;
                NextStrip.weight = w;
                NextStrip.time = time + time_dz + time_toReadout + G4RandGauss::shoot(0., uRwellc.sigma_time);
                strip_found_temp.push_back(NextStrip);
            }
        }
        clus++;
    }

    for (auto& s : strip_found_temp) {
        if (Nel_left == 0 || renorm >= 1.0) {
            s.weight = 0;
        } else {
            double w = s.weight / (1.0 - renorm);
            int N = GetBinomial(Nel_left, w);
            renorm += s.weight;
            s.weight = N;
            Nel_left -= N;
        }
    }

    for (auto& s : strip_found_temp) {
        if (s.weight > 0) strip_found.push_back(s);
    }

    if (strip_found.empty()) {
        ClosestStrip.numberID = -15000;
        ClosestStrip.weight = 1;
        ClosestStrip.time = -1;
        strip_found.push_back(ClosestStrip);
    }

    return strip_found;
}


// computes the weight (i.e., fraction of total charge) deposited on a given strip due to a hit occurring at position (x, y, z).
// models charge spreading due to transverse diffusion and calculates how much of that charge lands on the given strip using a 2D Gaussian convolution.
double uRwell_strip::Weight_td(int strip, double x, double y, double z, uRwellConstants uRwellc)
{
    if (!Build_strip(strip, uRwellc)) return -1;
    double wx = erf((strip_x + strip_length / 2 - x) / (uRwellc.sigma_td * sqrt(2))) -
                erf((strip_x - strip_length / 2 - x) / (uRwellc.sigma_td * sqrt(2)));
    double wy = erf((strip_y + uRwellc.get_strip_width(strip) / 2 - y) / (uRwellc.sigma_td * sqrt(2))) -
                erf((strip_y - uRwellc.get_strip_width(strip) / 2 - y) / (uRwellc.sigma_td * sqrt(2)));
    return fabs(wx * wy) / 4.0;
}

// function geometrically defines a strip
bool uRwell_strip::Build_strip(int strip, uRwellConstants uRwellc)
{
    double pos = strip * uRwellc.get_strip_pitch() - uRwellc.HalfSizeXY;
    if (uRwellc.get_strip_kind() == "strip_x") {
        strip_endpoint1 = G4ThreeVector(-uRwellc.HalfSizeXY, pos, uRwellc.Zhalf);
        strip_endpoint2 = G4ThreeVector(+uRwellc.HalfSizeXY, pos, uRwellc.Zhalf);
    } else if (uRwellc.get_strip_kind() == "strip_y") {
        strip_endpoint1 = G4ThreeVector(pos, -uRwellc.HalfSizeXY, uRwellc.Zhalf);
        strip_endpoint2 = G4ThreeVector(pos, +uRwellc.HalfSizeXY, uRwellc.Zhalf);
    } else {
        return false;
    }

    strip_length = cal_length(strip_endpoint1, strip_endpoint2);
    G4ThreeVector local1 = change_of_coordinates(strip_endpoint1, uRwellc);
    G4ThreeVector local2 = change_of_coordinates(strip_endpoint2, uRwellc);
    strip_y = local1.y();
    strip_x = 0.5 * (local1.x() + local2.x());
    return true;
}


G4ThreeVector uRwell_strip::change_of_coordinates(G4ThreeVector A, uRwellConstants uRwellc)
{
    return A; // Identity for square geometry
}

double uRwell_strip::cal_length(G4ThreeVector A, G4ThreeVector B)
{
    return sqrt(pow(B.x() - A.x(), 2) + pow(B.y() - A.y(), 2));
}

bool uRwell_strip::pointOnsegment(G4ThreeVector X, G4ThreeVector A, G4ThreeVector B)
{
    return (X.x() >= fmin(A.x(), B.x()) && X.x() <= fmax(A.x(), B.x()) &&
            X.y() >= fmin(A.y(), B.y()) && X.y() <= fmax(A.y(), B.y()));
}

G4ThreeVector uRwell_strip::intersectionPoint(double m, double c, G4ThreeVector A, G4ThreeVector B)
{
    double mT = (B.y() - A.y()) / (B.x() - A.x());
    double cT = A.y() - mT * A.x();
    double x = (cT - c) / (m - mT);
    double y = m * x + c;
    return G4ThreeVector(x, y, A.z());
}

double uRwell_strip::GetBinomial(double n, double p)
{
    double result = CLHEP::RandBinomial::shoot(n, p);
    return result < 0 ? 0 : result;
}

int uRwell_strip::Number_of_strip(uRwellConstants uRwellc)
{
    return static_cast<int>(2 * uRwellc.HalfSizeXY / uRwellc.get_strip_pitch());
}

int uRwell_strip::strip_id(int i, uRwellConstants uRwellc)
{
    return Number_of_strip(uRwellc) / 2 + i;
}

