// gemc headers
#include "uRwell_hitprocess.h"
#include "uRwell_strip.h"

// geant4 headers
#include "G4FieldManager.hh"
#include "G4Field.hh"
#include "G4CachedMagneticField.hh"
#include "CLHEP/Vector/ThreeVector.h"
#include "G4Trap.hh"


// CLHEP units
#include "CLHEP/Units/PhysicalConstants.h"
using namespace CLHEP;

// ccdb
#include <CCDB/Calibration.h>
#include <CCDB/Model/Assignment.h>
#include <CCDB/CalibrationGenerator.h>
using namespace ccdb;

static uRwellConstants initializeuRwellConstants(int runno, string digiVariation = "default", string digiSnapshotTime = "no", bool accountForHardwareStatus = false)
{
	// all these constants should be read from CCDB
	uRwellConstants urwellC;
	
	// do not initialize at the beginning, only after the end of the first event,
	// with the proper run number coming from options or run table
	if(runno == -1) return urwellC;
	string timestamp = "";
	if(digiSnapshotTime != "no") {
		timestamp = ":"+digiSnapshotTime;
	}
	
	// database
	urwellC.runNo = runno;
	urwellC.date       = "2022-08-23";
	if(getenv ("CCDB_CONNECTION") != nullptr)
		urwellC.connection = (string) getenv("CCDB_CONNECTION");
	else
		urwellC.connection = "mysql://clas12reader@clasdb.jlab.org/clas12";
	

	// all dimensions are in mm
	 
	/*number of strip in each chambers*/
	urwellC.number_strip_chamber[0] = 128;
	urwellC.number_strip_chamber[1] = 128;
	urwellC.number_strip_chamber[2] = 128;
	urwellC.number_strip_chamber[3] = 128;
	
	urwellC.number_of_strip = 512; //Total number of strip
	urwellC.stripX_pitch = 1.;  //mm
	urwellC.stripY_pitch = 1.;  //mm

	for (int i = 0; i < 4; i++) {
		urwellC.stripX_width[i] = 0.4;
		urwellC.stripY_width[i] = 0.4;
	}

	urwellC.w_i = 25.0; 	//ionization potential assumed to be 25 eV
	urwellC.sigma_td = 0.5; // effective value to take into account transverse diffusion + charge dispersion
	urwellC.nb_sigma = 5;   // Number of sigma to study around the closest strip
	urwellC.gain = 1E4;
	
	// drift velocity
	urwellC.v_drift = 5E-3; // velocity drift [cm/ns]
	urwellC.sigma_time = 20; // time resolution 20 ns
	
	return urwellC;
}


// uses IDs from MHit to build the digitized hit map dgtz, assigning ADC values and time
map<string, double>uRwell_HitProcess :: integrateDgt(MHit* aHit, int hitn) 
{
	map<string, double> dgtz;
	vector<identifier> identity = aHit->GetId();

	rejectHitConditions = false;
	writeHit = true;

	//uRwellConstants uRwellC;
	trueInfos tInfos(aHit);
	
	
	dgtz["hitn"]   = hitn;
	dgtz["sector"] = identity[1].id;
	dgtz["layer"]  = identity[2].id;
	dgtz["component"]  = identity[3].id;
    if(identity[3].id == -15000){
    	dgtz["ADC_ADC"]  = 0;
    	dgtz["ADC_time"] = 0;
    }else{
    	dgtz["ADC_ADC"]  = (int) (uRwellC.gain * 1e6 * tInfos.eTot / uRwellC.w_i);
    	dgtz["ADC_time"] = identity[3].time;
    }
	dgtz["ADC_ped"]   = 0;
	
	cout << "[uRwell HIT] " << dgtz["hitn"]
     << ", Sector: " << dgtz["sector"]
     << ", Layer: " << dgtz["layer"]
     << ", Component: " << dgtz["component"]
     << ", ADC_ADC: " << dgtz["ADC_ADC"]
     << endl;

	// define conditions to reject hit
	if (rejectHitConditions) {
		writeHit = false;
	}

	return dgtz;
	
}

/*map<string, double> uRwell_HitProcess::integrateDgt(MHit* aHit, int hitn)
{
    map<string, double> dgtz;
    const auto& identity = aHit->GetId();

    rejectHitConditions = false;
    writeHit = true;

    trueInfos tInfos(aHit);

    // indices consistent with processID()
    constexpr int kSector = 1;
    constexpr int kLayer  = 3;
    constexpr int kComp   = 4;

    // bounds-safe reads
    auto getId   = [&](int i){ return (int)(identity.size() > (size_t)i ? identity[i].id   : -999); };
    auto getTime = [&](int i){ return        identity.size() > (size_t)i ? identity[i].time : 0.0 ; };

    const int sector = getId(kSector);
    const int layer  = getId(kLayer);
    const int comp   = getId(kComp);

    dgtz["hitn"]      = hitn;
    dgtz["sector"]    = sector;
    dgtz["layer"]     = layer;      // odd = X, even = Y (as set in processID)
    dgtz["component"] = comp;       // strip number (or -15000)

    if (comp == -15000) {
        dgtz["ADC_ADC"]  = 0;
        dgtz["ADC_time"] = 0;
    } else {
        dgtz["ADC_ADC"]  = (int)(uRwellC.gain * 1e6 * tInfos.eTot / uRwellC.w_i);
        dgtz["ADC_time"] = getTime(kComp);  // time from the strip slot
    }
    dgtz["ADC_ped"]   = 0;
    dgtz["ADC_order"] = 0; // optional but matches your bank’s “always 0”

    std::cout << "[uRwell HIT] " << dgtz["hitn"]
              << ", Sector: "    << dgtz["sector"]
              << ", Layer: "     << dgtz["layer"]
              << ", Component: " << dgtz["component"]
              << ", ADC_ADC: "   << dgtz["ADC_ADC"]
              << std::endl;

    if (rejectHitConditions) writeHit = false;
    return dgtz;
}*/



vector<identifier> uRwell_HitProcess :: processID(vector<identifier> id, G4Step* aStep, detector Detector)
{	
	vector<identifier> yid;
	uRwell_strip URwell_strip;

	
	G4ThreeVector   xyz  = aStep->GetPostStepPoint()->GetPosition();
	//< Local Coordinates of interaction
	G4ThreeVector  lxyz  = aStep->GetPreStepPoint()->GetTouchableHandle()->GetHistory()->GetTopTransform().TransformPoint(xyz); 
	
	//debug
	/*double Edep = aStep->GetTotalEnergyDeposit();
	if (Edep < 5e-5)
    cout << "[Edep] = " << Edep << " MeV — small energy step" << endl;*/

	double depe = aStep->GetTotalEnergyDeposit();
	double time = aStep->GetPostStepPoint()->GetGlobalTime();
		
	// Optionally inspect G4Trap if needed
    const G4VTouchable* TH = aStep->GetPreStepPoint()->GetTouchable();
    G4Trap* Trap = dynamic_cast<G4Trap*>(TH->GetSolid());

    if (Trap != nullptr) {
        // std::cout << Trap->GetName() << std::endl;
        // Compatibility stub in case we ever need to identify prototype shapes
        // bool isProto = Trap->GetName().find("proto") != std::string::npos;
        // Trapezoid values are not used anymore, but left here if needed for debugging:
        // double Xhalf_base = Trap->GetXHalfLength1();
        // double Xhalf_Largebase = Trap->GetXHalfLength2();
        // double Yhalf = Trap->GetYHalfLength1();
        // double Zhalf = Trap->GetZHalfLength();
    }
		

	// X Strips
    uRwellC.get_strip_info("strip_x");
    vector<uRwell_strip_found> multi_hit_x = URwell_strip.FindStrip(lxyz, depe, uRwellC, time);
	int n_multi_hits_x = multi_hit_x.size();


    for(int h=0; h<n_multi_hits_x; h++){

    		for(int j=0; j<5; j++)
    		{
    			// j=0 region ; j=1 sector; j2 chamber; j3 layer; j4 component

    			identifier this_id;
    			this_id.name       = id[j].name;
    			this_id.rule       = id[j].rule;

    			if(j==0) this_id.id = id[j].id;
    			if(j==1) this_id.id = id[j].id;
    			if(j==2) this_id.id = id[j].id;
    			if(j==3) {
    				this_id.id = 2*id[0].id-1;
    			}
    			this_id.time       = id[j].time;

    			if(j==4){    //J==4 strip ID
    				if(id[2].id>0) {
					    if(multi_hit_x.at(h).numberID ==-15000){
					    	this_id.id  = multi_hit_x.at(h).numberID ;
					    } else {
					    	this_id.id  = multi_hit_x.at(h).numberID + std::accumulate(uRwellC.number_strip_chamber,uRwellC.number_strip_chamber +id[2].id-1,0);
					    }
    				}else this_id.id  = multi_hit_x.at(h).numberID;
    					this_id.time       = multi_hit_x.at(h).time;

    					}

    			this_id.TimeWindow = id[j].TimeWindow;
    			this_id.TrackId    = id[j].TrackId;
    			this_id.id_sharing = multi_hit_x.at(h).weight/(uRwellC.gain*1e6*depe/uRwellC.w_i);

    			yid.push_back(this_id);
    		}

    }

	
    // Y Strips
    uRwellC.get_strip_info("strip_y");
	vector<uRwell_strip_found> multi_hit_y = URwell_strip.FindStrip(lxyz, depe, uRwellC, time);
	int n_multi_hits_y = multi_hit_y.size();

	 for(int h=0; h<n_multi_hits_y; h++){
	 		for(int j=0; j<5; j++)
	 		{
	 			identifier this_id;
				this_id.name       = id[j].name;
				this_id.rule       = id[j].rule;
				if(j==0) this_id.id = id[j].id;
				if(j==1) this_id.id = id[j].id;
				if(j==2) this_id.id = id[j].id;
				if(j==3) this_id.id = 2*id[0].id;
				this_id.time       = id[j].time;

				if(j==4){    //J==4 strip ID
				   if(id[2].id>0) {
					    if(multi_hit_y.at(h).numberID ==-15000){
					    	this_id.id  = multi_hit_y.at(h).numberID ;
					    } else {
					    	this_id.id  = multi_hit_y.at(h).numberID + std::accumulate(uRwellC.number_strip_chamber,uRwellC.number_strip_chamber +id[2].id-1,0);
					    }

				   }else this_id.id  = multi_hit_y.at(h).numberID;
				   	   this_id.time       = multi_hit_y.at(h).time;
				}
				this_id.TimeWindow = id[j].TimeWindow;
				this_id.TrackId    = id[j].TrackId;
				this_id.id_sharing = multi_hit_y.at(h).weight/(uRwellC.gain*1e6*depe/uRwellC.w_i);
				yid.push_back(this_id);
	 	}
	 		}
	
	
	return yid;
	
}



// - electronicNoise: returns a vector of hits generated / by electronics.
vector<MHit*> uRwell_HitProcess :: electronicNoise()
{
	vector<MHit*> noiseHits;
	
	// first, identify the cells that would have electronic noise
	// then instantiate hit with energy E, time T, identifier IDF:
	//
	// MHit* thisNoiseHit = new MHit(E, T, IDF, pid);
	
	// push to noiseHits collection:
	// noiseHits.push_back(thisNoiseHit)
	
	return noiseHits;
}

// - charge: returns charge/time digitized information / step
map< int, vector <double> > uRwell_HitProcess :: chargeTime(MHit* aHit, int hitn)
{
	map< int, vector <double> >  CT;
	
	return CT;
}

// - voltage: returns a voltage value for a given time. The inputs are:
// charge value (coming from chargeAtElectronics)
// time (coming from timeAtElectronics)
double uRwell_HitProcess :: voltage(double charge, double time, double forTime)
{
	return 0.0;
}

map< string, vector <int> >  uRwell_HitProcess :: multiDgt(MHit* aHit, int hitn)
{
	map< string, vector <int> > MH;
	
	return MH;
}

void uRwell_HitProcess::initWithRunNumber(int runno)
{
	string digiVariation    = gemcOpt.optMap["DIGITIZATION_VARIATION"].args;
	string digiSnapshotTime = gemcOpt.optMap["DIGITIZATION_TIMESTAMP"].args;
	
	if(uRwellC.runNo != runno) {
		cout << " > Initializing " << HCname << " digitization for run number " << runno << endl;
		uRwellC = initializeuRwellConstants(runno, digiVariation, digiSnapshotTime, accountForHardwareStatus);
		uRwellC.runNo = runno;
	}
}



// this static function will be loaded first thing by the executable
uRwellConstants uRwell_HitProcess::uRwellC = initializeuRwellConstants(1);
