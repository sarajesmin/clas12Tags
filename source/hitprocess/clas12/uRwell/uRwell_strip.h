//updated for square 10x10 cm^2 μRWELL detector with X/Y strips 
//Sara L. June 2025

#ifndef uRwell_strip_H
#define uRwell_strip_H 1

#include "G4ThreeVector.hh"
#include <string>
#include <vector>
#include <map>
#include <algorithm>
using namespace std;

class uRwellConstants
{
public:

	// database
	int    runNo;
	string date;
	string connection;
	char   database[80];
	
    // Geometry for square detector
    double HalfSizeXY; // half-length for both X and Y (square)
    double Zhalf;      // half drift gap

    // Strip configuration
    int number_of_strip;
    int number_strip_chamber[4];

    double stripX_pitch;
    double stripX_width[4];
    double stripY_pitch;
    double stripY_width[4];

    // Detector response
    double w_i;
    double sigma_td;
    int nb_sigma;
    double gain;
    double v_drift;
    double sigma_time;
    double v_eff_readout = 0;

private:
    double strip_pitch;
    double strip_width[4];
    string kind_strip;

public:
    inline void get_strip_info(string a){
        if (a == "strip_x") {
            strip_pitch = stripX_pitch;
            copy(begin(stripX_width), end(stripX_width), begin(strip_width));
            kind_strip = a;
        } else if (a == "strip_y") {
            strip_pitch = stripY_pitch;
            copy(begin(stripY_width), end(stripY_width), begin(strip_width));
            kind_strip = a;
        }
    }
    inline double get_strip_pitch() { return strip_pitch; }
    inline double get_strip_width(int strip) {
        if (strip < 256/2) return strip_width[0];
        else return strip_width[1]; // fallback for now
    }
    inline string get_strip_kind() { return kind_strip; }
};

class uRwell_strip_found
{
public:
    int numberID;
    double weight;
    double time;
};

class uRwell_strip
{
public:
    int Nel;
    double y_real;
    double x_real;
    double strip_x;
    double strip_y;
    double strip_length;
    G4ThreeVector strip_endpoint1;
    G4ThreeVector strip_endpoint2;

    vector<uRwell_strip_found> FindStrip(G4ThreeVector xyz, double Edep, uRwellConstants uRwellc, double time);
    void Carac_strip(int strip, uRwellConstants uRwellc);
    double Weight_td(int strip, double x, double y, double z, uRwellConstants uRwellc);
    bool Build_strip(int strip, uRwellConstants uRwellc);

    G4ThreeVector intersectionPoint(double m, double c, G4ThreeVector A, G4ThreeVector B);
    double cal_length(G4ThreeVector A, G4ThreeVector B);
    bool pointOnsegment(G4ThreeVector X, G4ThreeVector A, G4ThreeVector B);
    G4ThreeVector change_of_coordinates(G4ThreeVector xyz, uRwellConstants uRwellc);

    double GetBinomial(double n, double p);
    int Number_of_strip(uRwellConstants uRwellc);
    int strip_id(int i, uRwellConstants uRwellc);
};

#endif
