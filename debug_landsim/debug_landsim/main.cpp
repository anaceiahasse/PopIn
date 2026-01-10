#include "../../src/simulator.h"

int main (int argc, char * const argv[]) {

        // Pointer to input stream. Start with standard input (keyboard)
        std::istream* in = &std::cin;
        std::ifstream file;
        TSimParam param;
        
        // Check if the user provided a command-line argument
        // argc > 1 means there is at least one argument after the program name
        if(argc > 1) {
          // Try to open the file specified in the first argument (argv[1])
          file.open(argv[1]);
            
          // If the file opened successfully, use it as the input stream
          if(file.is_open()) in = &file;
          else std::cerr << "Failed to open " << argv[1] << "\n";
        }
    
        // Now we read from the chosen input stream (either file or stdin)
        std::string s;
    
        param.land = new Mat_DP(.5,100,100);
        cout << "initpopulation:\n";
        *in >> param.initpopulation;
        cout << "nsteps:\n";
        *in >> param.nsteps;
        cout << "hrsize:\n";
        *in >> param.hrsize;
        cout << "birthrate:\n";
        *in >> param.birthrate;
        cout << "breedingage:\n";
        *in >> param.breedingage;
        cout << "survival or maximum age:\n";
        *in >> param.survival;
        cout << "distanceweight:\n";
        *in >> param.distanceweight;
        cout << "dispersal distance:\n";
        *in >> param.dispersaldistance;
        cout << "dispersal mode:\n";
        *in >> param.dispersalmode;
        cout << "sink avoidance:\n";
        *in >> param.sinkavoidance;
        cout << "neigh avoidance:\n";
        *in >> param.neighavoidance;
        cout << "sink mortality:\n";
        *in >> param.sinkmortality;
        cout << "filename:\n";
        *in >>  param.filename;
        
        TSimulator simulator(param);
        
        for (int i=0; i<simulator.GetNSteps(); i++)
            simulator.Step();
        
        return 0;
}

