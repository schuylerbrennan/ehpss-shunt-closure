/* The sor06.C main program */

#include "sor06.h"
#include "tools.h"
#include "arteries.h"
#include "junction.h"

extern "C"  void impedance_init_driver_(int *tmstps);

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <ctime>
#include <cstring>
#include <iostream>
#include <fstream>

using namespace std;

double Tper;
double Period;
double bound_thick;
double p0;
double k;
double Deltat;
int    tmstps;
int    plts;

// The vessel-network is specified and initialized, and the flow and
// pressures are to be determed. All global constants must be defined
// in the header file. That is the number of dots per cm, and the number
// of vessels.
int main(int argc, char *argv[])
{
    double tstart, tend, finaltime;
    // Declare parameters
    double p0 ;
    double f1, f2, f3, fs1, fs2, fs3;
    double STpar_1,STpar_2, lrr, rm;
    double k1r, k2r, k3r;
    int total_vessels, total_terminal, total_conn, num_pts, id, total_root, shunt_ID, max_hour;
    int ST_calc;
    // double ves_angle; 
    // Setting this to 1 will use the
    // ST parameters that have been previously generated
    
    if (argc < 4) {
        fprintf(stdout,"Not enough entries: Only %d inputs. Exiting now.\n",argc);
        return 1;
    }
    int cycles = 1; // NOTE: Can make this a parameter to pass in
    
    // Load in network parameters
    total_vessels  = atoi(argv[1]);
    total_terminal = atoi(argv[2]);
    num_pts        = atoi(argv[3]);
    id             = atoi(argv[4]);
    p0             = atof(argv[5])*p0ND;
    Tper           = atof(argv[6]);
    tmstps         = atof(argv[7]); // The number of timesteps per period. Match Qin, power of 2
    plts           = atof(argv[8]); // Number of plots per period.
    total_root     = atof(argv[9]);
    shunt_ID       = atof(argv[10]);
    max_hour       = atof(argv[11]);

    Period         = Tper*PeriodND;
    k              = Period/tmstps;       
    Deltat         = Period/plts;
    bound_thick    = sqrt(Tper)*bound_thickness_nondim;

    int ref_state = 1; // indicates whether to save WSS as the reference state
    

    total_conn     = total_vessels-total_terminal;
    nbrves         = total_vessels;

    double percent_in[total_root];

    // A parameter that can alleviate calculating the impedance for each iteration
    ST_calc = 1;

    char namepuRAD[20];
    sprintf(namepuRAD, "radius_time_%d.2d",id);
    FILE *fpRAD = fopen (namepuRAD, "w"); // All vessels: inlet and outlet values

    // Workspace used by bound_bif
    for(int i=0; i<24; i++) fjac[i] = new double[24];
    
    tstart = 0.0; // Starting time.

    int hours = 0;
     
    // The number of vessels in the network is given when the governing array of
    // vessels is declared.
     
    impedance_init_driver_(&tmstps);

    Tube *Arteries[nbrves]; // Array of blood vessels.
    
    int conn_rows = 2*total_vessels; // Initialize with double the number of vessels
    int conn_cols = max_D; // This is defined so that we can have trifurcations if needed.
    int connectivity_matrix[conn_rows][conn_cols];
    int terminal_vessels[total_terminal];
    
    // Begin sequence of loading text files
    FILE *conn;
    conn = fopen("connectivity.txt","rt");
    int parent, daughter1, daughter2, daughter3, r_in;
    
    // Define boolean vector for converging flow
    int conv_flag[total_vessels];
    int parent_counter[total_vessels];
    int second_parent[total_vessels];
    int first_parent[total_vessels];
    for (int i=0; i<total_vessels; i++) conv_flag[i]=0;
    for (int i=0; i<total_vessels; i++) parent_counter[i]=0;
    for (int i=0; i<total_vessels; i++) second_parent[i]=-1;
    for (int i=0; i<total_vessels; i++) first_parent[i]=-1;
    
    // Check to see if we have the connecitivity file
    int conn_id = 0;
    if (conn == NULL) {
       fprintf(stdout,"Error: Connectivity File Does Not Exist \n");
       return 1;
    }
    while ((r_in = fscanf(conn, "%d %d %d %d", &parent, &daughter1, &daughter2, &daughter3)) != EOF) {
       connectivity_matrix[conn_id][0] = parent;
       connectivity_matrix[conn_id][1] = daughter1;
       connectivity_matrix[conn_id][2] = daughter2;
       connectivity_matrix[conn_id][3] = daughter3;
       conn_id++;
        
       if (daughter1<0) {
           //fprintf(stdout, "negative daughter 1 %d\n", daughter1);
           conv_flag[-1*daughter1] = -1;
       }
       if (daughter2<0) {
           //fprintf(stdout, "negative daughter 2 %d\n", daughter2);            
           conv_flag[-1*daughter2] = -1;
       }
       if (daughter3<0) {
           //fprintf(stdout, "negative daughter 3 %d\n", daughter3);
           conv_flag[-1*daughter3] = -1;
       }
       if (daughter1>0){
           parent_counter[daughter1] += 1; 
           if(parent_counter[daughter1]==1){
                first_parent[daughter1] = parent;
           }
           if(parent_counter[daughter1]>1){
                second_parent[daughter1] = parent;
           }
       }
       if (daughter2>0){
           parent_counter[daughter2] += 1;
           if(parent_counter[daughter2]==1){
                first_parent[daughter2] = parent;
           }
           if(parent_counter[daughter2]>1){
                second_parent[daughter2] = parent;
           }
       }
       if (daughter3>0){
           parent_counter[daughter3] += 1;
           if(parent_counter[daughter3]==1){
                first_parent[daughter3] = parent;
           }
           if(parent_counter[daughter3]>1){
                second_parent[daughter3] = parent;
           }
       }
    }
    fclose(conn);
    size_conn = conn_id-1;

    int j = 0;
    while(j<conn_id){
        if(parent_counter[j]>1){
            conv_flag[j] = -1;
        }
        j++;
    }

    // Load in terminal vessels
    
    FILE *terminal_file;
    terminal_file = fopen("terminal_vessels.txt","rt");
    for (int i=0; i<total_terminal; i++) {
        fscanf(terminal_file, "%d", &terminal_vessels[i]);
    }
    fclose(terminal_file);
   
    // Load in Dimensions
    FILE *dim_file;
    dim_file = fopen("Dimensions.txt","rt");
    double dimensions_matrix[total_vessels][3];
    for (int dim_ID = 0; dim_ID < total_vessels; dim_ID++) {
        fscanf(dim_file, "%5lf %5lf %5lf", &dimensions_matrix[dim_ID][0],&dimensions_matrix[dim_ID][1],&dimensions_matrix[dim_ID][2]);
    }
    fclose(dim_file);

    double area_sum = 0.0;

    for (int i =0; i < total_root; i++){
        area_sum = area_sum + (M_PI*pow(dimensions_matrix[i][1],2)); // calculates total area of the inflow vessels
    }

    for (int i =0; i < total_root; i++){
        percent_in[i] = (M_PI*pow(dimensions_matrix[i][1],2))/area_sum; // calculates percentage of inflow volume assigned to each root vessel
        cout << percent_in[i] << '\n'; 
    }
    
    /* Upload specific stiffness and ST values: 
    * Want to upload all the stiffness (large and small artery) from
    * a txt file. */

    char nameStiffness[20];
    sprintf(nameStiffness,"stiffness_%d.txt", id);	
    FILE *stiff_file = fopen(nameStiffness,"rt");
	
    double stiffness[total_vessels][3];
    for (int stiff_ID = 0; stiff_ID < total_vessels; stiff_ID++) {
        fscanf(stiff_file, "%lf %lf %lf", &stiffness[stiff_ID][0],&stiffness[stiff_ID][1],
               &stiffness[stiff_ID][2]);
    }
    fclose(stiff_file);
    
    char nameSTpars[20];
    sprintf(nameSTpars,"STpars_%d.txt", id);	
    FILE *ST_file = fopen(nameSTpars,"rt");
	
    double ST[total_terminal][7];
    for (int term_ID = 0; term_ID < total_terminal; term_ID++) {
        fscanf(ST_file, "%lf %lf %lf %lf %lf %lf %lf", &ST[term_ID][0],
        &ST[term_ID][1],&ST[term_ID][2],&ST[term_ID][3],&ST[term_ID][4],&ST[term_ID][5],&ST[term_ID][6]);
    }
    fclose(ST_file);
    
    FILE *taper_file;
    taper_file = fopen("TRpars.txt","rt");
    double TR[total_vessels][3];
    for (int taper_ID = 0; taper_ID < total_vessels; taper_ID++) {
        fscanf(taper_file, "%lf %lf %lf", &TR[taper_ID][0],
        &TR[taper_ID][1],&TR[taper_ID][2]);
    }
    fclose(taper_file);
    
    FILE *angle_file;
    angle_file = fopen("Angle.txt","rt");
    double ves_angle[total_vessels];
    for (int angle_ID = 0; angle_ID < total_vessels; angle_ID++) {
        fscanf(angle_file, "%lf", &ves_angle[angle_ID]);
    }
    fclose(angle_file);

    FILE *sten_file;
    sten_file = fopen("LossCoef.txt", "rt");
    double Sten[total_vessels][5]; // Columns: [stenfactor, lengthfactor, ku, kt, kv]
    for (int sten_ID = 0; sten_ID < total_vessels; sten_ID++) {
           fscanf(sten_file, "%lf %lf %lf %lf %lf",
           &Sten[sten_ID][0], &Sten[sten_ID][1], &Sten[sten_ID][2],
           &Sten[sten_ID][3], &Sten[sten_ID][4]);
          //fprintf(stdout, "sten %lf %lf %lf %lf %lf \n", Sten[sten_ID][0],Sten[sten_ID][1],Sten[sten_ID][2],Sten[sten_ID][3],Sten[sten_ID][4]);
    }
    fclose(sten_file);
    
    /* Initialization of the Arteries.
    * The tube class takes in the following values (in this order)
    * Length: the length of the artery
    * Top radius: the radius at the entry of the vessel
    * Bottom radius: the radius at the end of the vessel
    *
    * Daughter Pointer: the pointer to the connectivity of all the blood
    * vessels, passed to junction.c
    * Tapering factors (k1r, k2r, k3r)
    *
    * Minimum radius: minimum radius (in ST)
    * Num Points: the number of pts (per non-dimensional length) to use in numerical solution
    *
    * Init: Set to 1 to make this vessel the inlet vessel (i.e., it gets a flow prescribed); set 0 else
    *
    * f1,f2,f3: Stiffness in the large blood vessels (Eh/r0 = f1*exp(f2*r0)+f3)
    * fs1,fs2,fs3: Stiffness in the small blood vessels (Eh/r0 = fs1*exp(fs2*r0)+fs3) (in ST)
    * STpar_1: the first parameter describing microvascular branching (could be alpha or asym) (in ST)
    * STpar_2: the second parameter describing microvascular branching (could be beta or expo) (in ST)
    * Length-radius ratio: the third parameter for microvasculature; relates length to radius (in ST)
    * Terminal-ID: ID of the terminal vessel, which is utilized when simultations are run without
    * recalculating the structured tree parameters (in ST)
    *
    * ST_calc: A flag to tell the code whether to recalculate the ST parameters (set to 0 to not calculate ST value)
    */
    
    // For trying to pass junction condition around
    int *daughter_ptr = &connectivity_matrix[0][0];
    int term_ID  = total_terminal-1;
    int stiff_ID = total_vessels-1;
    int taper_ID = total_vessels-1;
    conn_id = total_conn-1;//+total_sten;
    
    if (total_vessels == 1) {
        f1  = stiffness[stiff_ID][0];
        f2  = stiffness[stiff_ID][1];
        f3  = stiffness[stiff_ID][2];
        
        STpar_1 = ST[term_ID][0];
        STpar_2 = ST[term_ID][1];
        lrr     = ST[term_ID][2];
        rm      = ST[term_ID][3];
        fs1     = ST[term_ID][4];
        fs2     = ST[term_ID][5];
        fs3     = ST[term_ID][6];
                        
        k1r     = TR[taper_ID][0];
        k2r     = TR[taper_ID][1];
        k3r     = TR[taper_ID][2];
        
        Arteries[0] = new Tube(dimensions_matrix[0][0], dimensions_matrix[0][1], dimensions_matrix[0][2], k1r, k2r, k3r,
                      daughter_ptr, rm, num_pts, 1,f1,f2,f3,fs1,fs2,fs3, STpar_1, STpar_2, lrr,0,ST_calc, ves_angle[0],Sten[0][0],Sten[0][1],Sten[0][2],Sten[0][3],Sten[0][4], first_parent[0], second_parent[0], percent_in[0]);
       }
    else if (total_vessels > 1) {
       for (int i=total_vessels-1; i>=0; i--) {
           f1  = stiffness[stiff_ID][0];
           f2  = stiffness[stiff_ID][1];
           f3  = stiffness[stiff_ID][2];
           stiff_ID--;
           
           k1r = TR[taper_ID][0];
           k2r = TR[taper_ID][1];
           k3r = TR[taper_ID][2];
           
           taper_ID--;
           if (0<=i && i<total_root) {
               Arteries[i] = new Tube(dimensions_matrix[i][0], dimensions_matrix[i][1], dimensions_matrix[i][2], k1r, k2r, k3r,
                               daughter_ptr, 0, num_pts, 1, f1,f2,f3, 0, 0,0, 0, 0, 0, 0, ST_calc, ves_angle[i],Sten[i][0],Sten[i][1],Sten[i][2],Sten[i][3],Sten[i][4], first_parent[i], second_parent[i], percent_in[i] );
           }
           else if (i == terminal_vessels[term_ID] && term_ID>=0) {
               STpar_1 = ST[term_ID][0];
               STpar_2 = ST[term_ID][1];
               lrr     = ST[term_ID][2];
               rm      = ST[term_ID][3];
               fs1     = ST[term_ID][4];
               fs2     = ST[term_ID][5];
               fs3     = ST[term_ID][6];

               if (conv_flag[i]<0){
                fprintf(stdout, "converging \n");
                Arteries[i] = new Tube(dimensions_matrix[i][0],dimensions_matrix[i][1],dimensions_matrix[i][2], k1r, k2r, k3r,
                               daughter_ptr, rm, num_pts, -1, f1,f2,f3, fs1,fs2,fs3, STpar_1,STpar_2, lrr, term_ID, ST_calc, ves_angle[i],Sten[i][0],Sten[i][1],Sten[i][2],Sten[i][3],Sten[i][4], first_parent[i], second_parent[i], 0 );
               }
               else{
                Arteries[i] = new Tube(dimensions_matrix[i][0],dimensions_matrix[i][1],dimensions_matrix[i][2], k1r, k2r, k3r,
                               daughter_ptr, rm, num_pts, 0, f1,f2,f3, fs1,fs2,fs3, STpar_1,STpar_2, lrr, term_ID, ST_calc, ves_angle[i],Sten[i][0],Sten[i][1],Sten[i][2],Sten[i][3],Sten[i][4], first_parent[i], second_parent[i], 0 );
               }
                term_ID--;
               
           }
           else if (conv_flag[i]<0)
           {
                fprintf(stdout, "converging \n");
                //SET INIT = -1
                Arteries[i] = new Tube( dimensions_matrix[i][0], dimensions_matrix[i][1], dimensions_matrix[i][2], k1r, k2r, k3r,
                daughter_ptr, 0, num_pts, -1, f1,f2,f3,0,0,0,0,0,0,0,ST_calc, ves_angle[i], Sten[i][0],Sten[i][1],Sten[i][2],Sten[i][3],Sten[i][4], first_parent[i], second_parent[i], 0);
           }
           else {
              Arteries[i] = new Tube(dimensions_matrix[i][0], dimensions_matrix[i][1], dimensions_matrix[i][2], k1r, k2r, k3r,
                              daughter_ptr, 0, num_pts, conv_flag[i], f1,f2,f3, 0,0,0, 0,0,0,0, ST_calc, ves_angle[i],Sten[i][0],Sten[i][1],Sten[i][2],Sten[i][3],Sten[i][4], first_parent[i], second_parent[i], 0 );
           }
       }
    }
     //exit(1);
    
    /* Solves the equations until time equals tend.
    * Rather than specifying the number of cycles as an input to the function,
    * we want to test to see if the solution has converged. If so, we should exit.*/

    // int period_counter = 1; // Count the number of periods you have solved for
    int period_counter = 0; // Count the number of periods you have solved for
    double sol_p1[tmstps],sol_p2[tmstps];
    tend = Deltat;
    
    // SOLVE THE MODEL ONCE First cardiac cycle (initialize reference waveform)
    // Note: Compute the pressure at the inlet
    double sse;

    double original_shunt_rad = Arteries[shunt_ID]->rtop;

    // prints initial radii of the network 
    for (int j=0; j<nbrves; j++) {
        Arteries[j] -> printAllRad (fpRAD, (Arteries[j]->N),WALL_MODEL,p0);
    }

       double tau_norm_sol = 1e+6;
       double tau_sol_tol  = 1e-5;


       double tau_ref[nbrves] = {0};
       char nameTauRef[26];
       sprintf(nameTauRef, "tau_reference_NAME.txt");
       

       if (ref_state == 0) {
            FILE *tau_file = fopen(nameTauRef, "rt");
                for (int tau_ID = 0; tau_ID < nbrves; tau_ID++){
                    fscanf(tau_file, "%lf", &tau_ref[tau_ID]);
                }
                fclose(tau_file);
       }


       double current_shunt_radius;

        
       double tau_new[nbrves] = {0};
       double alpha_0[nbrves];
       for (int s=0; s<nbrves; s++) {
            alpha_0[s] = 0.1;
       } 
     

       int tau_conv_flag = 0; 

       char namepuALL[20];
       sprintf(namepuALL, "output_%d.2df",id);
       FILE *fpALL = fopen (namepuALL, "w"); // All vessels: inlet and outlet values

        while(hours < max_hour){

            int first = 1;
            
            int sol_ID = 0;
            period_counter++;

            if (hours == 0 || tau_conv_flag == 1 ){

                while (tend<=period_counter*Period) {
                    solver (Arteries, tstart, tend, k, WALL_MODEL, total_root, shunt_ID);
                    sol_p1[sol_ID] = Arteries[0]->P(0,Arteries[0]->Anew[0],WALL_MODEL); // for printing
                    sol_p1[sol_ID] *= rho*g*Lr/conv;
                    tstart = tend;
                    tend   = tend + Deltat; // The current ending time is increased by Deltat.
                    sol_ID++;
                }

            }
            
            tau_conv_flag = 0;
            while (tau_conv_flag == 0 || tend<15*Period || tau_norm_sol>=tau_sol_tol) {
            sol_ID = 0;
            sse    = 0;
            period_counter++;

            for (int s=0; s<nbrves; s++) {
                tau_new[s] = 0;
            }

            while (tend<=period_counter*Period) {
                solver (Arteries, tstart, tend, k, WALL_MODEL, total_root, shunt_ID);
                sol_p2[sol_ID] = Arteries[0]->P(0,Arteries[0]->Anew[0],WALL_MODEL); // for printing
                sol_p2[sol_ID] *= rho*g*Lr/conv;
                sse = sse+ sq(sol_p1[sol_ID]-sol_p2[sol_ID]);
                tau_norm_sol = sse;

                double integrated_tau = 0.0;

                if (ref_state == 1 && period_counter == 15) {
                    for (int s=0; s<nbrves; s++) {
                        int mid_point = Arteries[s]->N/2;
                        double local_flow = std::abs(Arteries[s]->Qnew[mid_point]);
                        double local_area = Arteries[s]->Anew[mid_point];
                        double local_radius = pow(local_area / M_PI, 0.5);

                        double tau_local = (4.0 * mu * local_flow) / (M_PI * pow(local_radius, 3));
                        integrated_tau = tau_local * Deltat;
                        tau_ref[s] += integrated_tau / 0.46;
                    }
                }

                if (period_counter > 15){

                    for (int s=0; s<nbrves; s++) {
                        int mid_point = Arteries[s]->N/2;
                        double local_flow = std::abs(Arteries[s]->Qnew[mid_point]);
                        double local_area = Arteries[s]->Anew[mid_point];
                        double local_radius = pow(local_area / M_PI, 0.5);

                        double tau_local = (4.0 * mu * local_flow) / (M_PI * pow(local_radius, 3));
                        integrated_tau = tau_local * Deltat;
                        tau_new[s] += integrated_tau / 0.46;
                    }
                }

                tstart = tend;
                tend   = tend + Deltat; // The current ending time is increased by Deltat.
                sol_ID++;
            }

            first += 1;

            
            if(ref_state == 1 && period_counter == 15){ //
                std::ofstream outfile(nameTauRef);
                for (int s=0; s<nbrves; s++) {
                    outfile << tau_ref[s] << "\n";
                }
                    outfile.close();
            }

            
            if (period_counter > 15){

                int tau_sum = 0;

                
                    for (int s=0; s<nbrves; s++) {
                    double update_ratio;
                    update_ratio = (1 + alpha_0[s]*((tau_new[s]-tau_ref[s])/tau_ref[s])); 

                    if(tau_conv_flag == 0){
                    if(s!=shunt_ID){
                        Arteries[s]->rtop = update_ratio*Arteries[s]->rtop;
                        Arteries[s]->rbot = Arteries[s]->rtop; 
                        Arteries[s]->update_radii(update_ratio);
                    }
                    }

                    if (tau_new[s] > 0.97*tau_ref[s] && tau_new[s] < 1.03*tau_ref[s]){
                        tau_sum += 1;
                    }
                    else if(s==shunt_ID || s==18){ // Here, 18 is the flow reversing vessel
                        tau_sum += 1;
                    }
                    else{
                    cout << s << " not converged" << "\n";
                    }


                    }

                if (tau_sum == nbrves){

                    tau_conv_flag = 1;

                    if(tau_norm_sol<tau_sol_tol){
                    
                    if(hours % 12 == 0){ 

                        for (int s=0; s<nbrves; s++) {
                        Arteries[s] -> printAllRad (fpRAD, (Arteries[s]->N),WALL_MODEL,p0);
                        }

                        if(hours%12 == 0){
                            period_counter++;
                            cycles = 5;
                            finaltime = (period_counter+(cycles-1))*Period;
                            int final_period_flag = 0;
                            while (tend <= finaltime) {
                            for (int j=0; j<nbrves; j++) {
                                int ArtjN = Arteries[j]->N;
                                for (int i=0; i<ArtjN; i++) {
                                    Arteries[j]->Qprv[i+1] = Arteries[j]->Qnew[i+1];
                                    Arteries[j]->Aprv[i+1] = Arteries[j]->Anew[i+1];
                                }
                            }
                                
                            // Solves the equations until time equals tend.
                            solver (Arteries, tstart, tend, k, WALL_MODEL, total_root, shunt_ID);
            
                            if(final_period_flag == 1){
                                for (int save_id=0; save_id<nbrves; save_id++) {
                                    Arteries[save_id] -> printAllt (fpALL, tend, Arteries[save_id]->N/4,WALL_MODEL,p0);
                                }
                                for (int save_id=0; save_id<nbrves; save_id++) {
                                    Arteries[save_id] -> printAllt (fpALL, tend, Arteries[save_id]->N/2,WALL_MODEL,p0);
                                }
                                for (int save_id=0; save_id<nbrves; save_id++) {
                                    Arteries[save_id] -> printAllt (fpALL, tend, 3*(Arteries[save_id]->N/4),WALL_MODEL,p0);
                                }
                                for (int save_id=0; save_id<nbrves; save_id++) {
                                    Arteries[save_id] -> printAllt (fpALL, tend, (Arteries[save_id]->N),WALL_MODEL,p0);
                                }

                            }
                    
                        
                                // The time within each print is increased.
                                tstart = tend;
                                tend   = tend + Deltat; // The current ending time is increased by Deltat.

                                if(tstart >= finaltime-Period){
                                        final_period_flag = 1;
                                }

                                }

                                
                                    }

                                    
                    }

                    period_counter += cycles-1;
                    hours += 1; // Increases the hour, n++
                        
                    }
                    
                    cout << "hour " << hours << '\n';

                    current_shunt_radius = original_shunt_rad * ((-1.0/672)*hours + 1);

                    if (shunt_ID < 1000){

                        if (current_shunt_radius > 0){
                        
                        Arteries[shunt_ID]->update_radii_shunt(current_shunt_radius);
                        Arteries[shunt_ID]->rtop = current_shunt_radius;
                        Arteries[shunt_ID]->rbot = current_shunt_radius;

                        }

                    }
                    
                    
                    // }
                                    
                }

                cout << tau_sum << "\n";

            }

            tau_norm_sol = sse;

            memcpy (sol_p1, sol_p2, sizeof(sol_p2));
            printf("NORM_SOL:%f\n",tau_norm_sol);

            }

        }
    

    period_counter++;
    cycles = 5;
    finaltime = (period_counter+(cycles-1))*Period;
    int final_period_flag = 0;
    while (tend <= finaltime) {
       for (int j=0; j<nbrves; j++) {
          int ArtjN = Arteries[j]->N;
          for (int i=0; i<ArtjN; i++) {
             Arteries[j]->Qprv[i+1] = Arteries[j]->Qnew[i+1];
             Arteries[j]->Aprv[i+1] = Arteries[j]->Anew[i+1];
          }
       }
        
       // Solves the equations until time equals tend.
       solver (Arteries, tstart, tend, k, WALL_MODEL, total_root, shunt_ID);
    
       
       
  
       if(final_period_flag == 1){
            for (int save_id=0; save_id<nbrves; save_id++) {
           Arteries[save_id] -> printAllt (fpALL, tend, Arteries[save_id]->N/4,WALL_MODEL,p0);
            }
            for (int save_id=0; save_id<nbrves; save_id++) {
                Arteries[save_id] -> printAllt (fpALL, tend, Arteries[save_id]->N/2,WALL_MODEL,p0);
            }
            for (int save_id=0; save_id<nbrves; save_id++) {
                Arteries[save_id] -> printAllt (fpALL, tend, 3*(Arteries[save_id]->N/4),WALL_MODEL,p0);
            }
            for (int save_id=0; save_id<nbrves; save_id++) {
                Arteries[save_id] -> printAllt (fpALL, tend, (Arteries[save_id]->N),WALL_MODEL,p0);
            }
       }
       
        
       // The time within each print is increased.
       tstart = tend;
       tend   = tend + Deltat; // The current ending time is increased by Deltat.

       if(tstart >= finaltime-Period){
            final_period_flag = 1;
       }
    }

    char nameRNew[20];
       sprintf(nameRNew, "RNew_%d.txt", id);
       std::ofstream outfile(nameRNew);
        for (int s=0; s<nbrves; s++) {
            outfile << Arteries[s]->rtop << "\n";
        }
        outfile.close();

    char nameTauNew[20];
       sprintf(nameTauNew, "TauNew_%d.txt", id);
       outfile.open(nameTauNew);
        for (int s=0; s<nbrves; s++) {
            outfile << tau_new[s] << "\n";
        }
        outfile.close();
    
    // In order to termate the program correctly the vessel network and hence
    // all the vessels and their workspace are deleted.
    for (int i=0; i<nbrves; i++) delete Arteries[i];
    
    // Matrices and arrays are deleted
    for (int i=0; i<24; i++) delete[] fjac[i];
    
    //fclose(fp1);
    //fclose(fq1);
    fclose(fpALL);
    fclose(fpRAD);
    
    return 0;
    }
