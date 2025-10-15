// BEM_propeller_optimization.cpp : This file contains the 'main' function. Program execution begins and ends there.
//

#define M_PI       3.14159265358979323846   // pi
#define RAD_TO_DEG  57.29577951 
#include <iostream>
#include <math.h>
#include <string.h>
#include <string>
#include <fstream>

using namespace std;

class Propeller {
private:

    static const int n_design_points = 10;
    float chord_fractions[n_design_points]; // the propeller geometry will be based on equaly spaced points allong a blade.

    static const int elements_per_design_point = 10;
    static const int elements = (n_design_points - 1) * elements_per_design_point; // this is the number of elements on the blade and t
    float pitch_angles[elements];

    // data for the lift and drag coefficients
    static const int n_coefficients = 25;
    float CL_CD_table[n_coefficients][3];

public:
    // these values will be set by the user

    float c_chord = 0.1f; // the maximum chord in [m]
    float start_r = 0.074f; // the radius at the root of the blade
    float v_free_stream = 0.0f; // the free stream velocity in [m/s]
    float w_velocity = 400.0f; // the rotational velocity in [rads/s]
    float p_pitch = 0.063f; // the distance the propeller travels in one turn [m]
    float pitch_offset = 5.0f/ RAD_TO_DEG;
    float r_radius = 0.036f; // the maximum radius of the propeller blade [m]
    float N_blades = 12.0f; // the number of blades [rads * deg * strain units]
    float density = 1.2f; // the density of the air [kg/m^3]

    float record_block[elements][15];// chord, radial position, velocity angle, pitch, angle of attack,a, a', cn, ct, F,pn,pt,v effective Tfraction, Mfraction
    float thrust = 0.0f;
    float torque = 0.0f;
    float total_efficiency = 0.0f;

    // initialize the propeller with user settings
    Propeller(float max_chord, float start_r_in, float free_stream_v, float rotational_w, float pitch_offset_in, float pitch, float radius_R, float number_blades, float airDensity);

    // will populate record with values for the given propeller values
    void CalculatePropellerStats();

    // will modify the propeller pitch and radius until it is optimal efficiency for given parameters
    void OptimizeForInputTorqueRotationalVelocityAndVelocity(float goal_torque, float goal_rotational_velocity);

    // same as above but will modify the propeller pitch at every design point instead of the overall pitch
    void CreateBestPropeller(float goal_torque, float goal_rotational_velocity);



    // the current element being analized
    int current_element_index = 0;

    // these values are used for claculations
    float chord = 0.0f;// current chord length
    float r = 0.0f;// current radial position
    float phi = 0.0f;// current velocity angle
    float theta = 0.0f;// current pitch angle
    float alpha = 0.0f; // current angle of attack
    float cn = 0.0f; // current axial thrust coefficient
    float ct = 0.0f; // current tangential drag coefficient
    float pn = 0.0f; // current axial force on current element
    float pt = 0.0f; // current drag force on current element
    float T_fraction = 0.0f; // thrust fraction
    float M_fraction = 0.0f; // torque fraction
    float CL = 0.0f; // lift coefficient
    float CD = 0.0f; // drag coefficient
    float v_effective = 0.0f; // effective velocity at this element
    float sigma = 0.0f; // intermediate value for calculating the induction factors a and a'
    float correction_f = 0.0f; // intermediate value for calculating the tip loss factor
    float correction_F = 1.0f; // tip loss factor
    float a_axial = 0.2f;// axial induction factor
    float axial_induced_v = 0.0f; // for very small free stream velocities this can help the solution converge
    float radial_induced_v = 0.5f; // tangential induction factor

    // variables used by the best propeller calculator
    float record_block_previous[elements][15];
    float last_torque = 0.0f;
    float last_radius = 0.0f;
    float best_aoa = 5.0f * M_PI / 180.0f;
    float pitch_errors = 1.0f;
    float pitch_error_goal = 0.1f;// normalize this as (pitch - ideal pitch)/ideal_pitch
    float torque_error_goal = 0.0001f;// normalize as (torque - goal torque)/goal_torque
    float torque_error = 1.0f;

    // properties of the simulation

    // induction factors from the previous iteration
    float last_axial_induced_v = 0.0f; 
    float last_radial_induced_v = 0.0f;
    // error in the induction factors
    float error_a_axial = 100.0f;
    float error_a_tangential = 100.0f;
    // target error
    float target_error = 0.0001f;
    // number of iterations
    int max_BEM_iterations = 1000;
    // current iteration
    int BEM_iteration = 0;

    // initialize table values
    void InitializeChordFractions();
    void InitializePitchAngles(); // this must be called every time the radius or pitch is changed
    void InitializeCoefficientTable();

    // these functions will interpolate between the values on the CL and CD tables to get the approximate CL and CD values
    void Set_CL_CD(float angle_of_attack);

    // should be called every time the current element index is changed
    void SetChord();

    // should be called every time the current element index is changed
    void SetRadialDist();

    // the BEM function
    void calculateBEM();

    // the integration function
    void calculateTotalForces();

    // this will get the pitches so the angle of attack allong the propeller is always at the best efficiency angle
    void OptimizeCurrentPitches();

    // this will change the radius of the propeller until a goal torque is reached
    void SizeForTorque(float goal_torque);


};

void Propeller::CreateBestPropeller(float goal_torque, float goal_rotational_velocity)
{

    std::cout << "running optimization..." << std::endl;

    // initalize pitch and w
    w_velocity = goal_rotational_velocity;
    //p_pitch = v_free_stream * 1.1f *2.0f*M_PI / w_velocity;

    // run optimization
    SizeForTorque(goal_torque);

    // run the optimize pitches function to get the current torque for this propeller when operating at optimal pitch
    OptimizeCurrentPitches();

    std::cout << "finished" << std::endl;

    string params[] = {
       "chord [m]",
       "radial position [m]",
       "velocity angle [deg]",
       "pitch angle [deg]",
       "angle of attack [deg]",
       "a",
       "a'",
       "cn",
       "ct",
       "F",
       "pn [N]",
       "pt [N]",
       "total velocity [m/s]",
       "thrust fraction",
       "torque fraction"
    };

    string outFileName = "p_";
    outFileName += to_string(p_pitch);
    outFileName += "_r_";
    outFileName += to_string(r_radius);
    outFileName += "_v_";
    outFileName += to_string(v_free_stream);
    outFileName += "_c_";
    outFileName += to_string(c_chord);
    outFileName += "_density_";
    outFileName += to_string(density);
    outFileName += ".CSV";

    // open file and check that it is open
    ofstream outFile;

    outFile.open(outFileName);

    if (!outFile.is_open()) {
        cout << "cannot create file:" << outFileName << endl;
    }

    // print parameter titles 
    for (int i = 0; i < sizeof(params) / sizeof(params[0]); i++) {
        outFile << params[i] << "," << flush;
    }

    outFile << endl;

    for (int i = 0; i < elements; i++) {
        outFile << record_block[i][0]
            << "," << record_block[i][1]
            << "," << record_block[i][2] * RAD_TO_DEG
            << "," << record_block[i][3] * RAD_TO_DEG
            << "," << record_block[i][4] * RAD_TO_DEG
            << "," << record_block[i][5]
            << "," << record_block[i][6]
            << "," << record_block[i][7]
            << "," << record_block[i][8]
            << "," << record_block[i][9]
            << "," << record_block[i][10]
            << "," << record_block[i][11]
            << "," << record_block[i][12]
            << "," << record_block[i][13]
            << "," << record_block[i][14]
            << flush;
        outFile << endl;
    }

    outFile << "thrust [N]: " << "," << thrust << "," << "torque [Nm]: " << "," << torque << "," << "efficiency: " << total_efficiency << endl;

    outFile.close();


}

void Propeller::SizeForTorque(float goal_torque)
{
    // calculate propeller stats once before running optimization to ensure that we have data to interpolate from
    calculateTotalForces();
    OptimizeCurrentPitches();

    float K = 0.0f;
    torque_error = 1.0f;

    // while the error is greater than acceptable, continue iterating
    while (torque_error > torque_error_goal)
    {
        // calculate new radius based on assumption that torque is proportional to r^4
        r_radius = pow( pow(r_radius,4)*goal_torque / torque, 0.25);

        // run the optimize pitches function to get the current torque for this propeller when operating at optimal pitch
        OptimizeCurrentPitches();
        std::cout << "radius: " << r_radius << " [m]" << endl;

        // calculate normalized error
        torque_error = abs(goal_torque - torque) / goal_torque;
        std::cout << "current torque error: " << torque_error << endl;
    }

}

void Propeller::OptimizeCurrentPitches() 
{
    calculateTotalForces();
    pitch_errors = 1.00f;
    // while the pitch errors are greater than ecceptable, contiue iterating
    // the pitch errors are how close the angle of attack is to the actual angle of attack
    for (int i = 0; i < elements; i++)
    {
        // T_fraction will scale the error of each element by its relative importance
        pitch_errors += abs((best_aoa - record_block[i][4]));
    }
    pitch_errors = pitch_errors / (best_aoa*(float)elements);
    std::cout << "current pitch error: " << pitch_errors << endl;

    while (pitch_errors > pitch_error_goal)
    {
        // for each pitch, calculate the new pitch by finding pitch that would result in an angle of attack being the optimal angle of attack
        for (int i = 0; i < elements; i++)
        {
            pitch_angles[i] = pitch_angles[i] + best_aoa - record_block[i][4];
            if (pitch_angles[i] >= (M_PI * 0.5))
            {
                pitch_angles[i] = M_PI * 0.5;
            }
        }

        // re-calculate the stats of the propeller
        calculateTotalForces();
        pitch_errors = 0.0f;

        // calculate the new pitch errors by summing the current errors on each element
        for (int i = 0; i < elements; i++)
        {
            // T_fraction will scale the error of each element by its relative importance
            pitch_errors += abs((best_aoa - record_block[i][4]));
        }
        pitch_errors = pitch_errors / (best_aoa * (float)elements);
        std::cout << "current pitch error: " << pitch_errors << endl;
    }
}

void Propeller::CalculatePropellerStats()
{
    std::cout << "Calculating propeller performance...." << std::endl;
    
    // initialize propeller geometry
    InitializeChordFractions();
    InitializePitchAngles();
    InitializeCoefficientTable();

    calculateTotalForces();
    // chord, radial position, velocity angle, pitch, angle of attack,a, a', cn, ct, F,pn,pt,v effective Tfraction, Mfraction

    string params[] = {
        "chord [m]",
        "radial position [m]",
        "velocity angle [deg]",
        "pitch angle [deg]",
        "angle of attack [deg]",
        "a",
        "a'",
        "cn",
        "ct",
        "F",
        "pn [N]",
        "pt [N]",
        "total velocity [m/s]",
        "thrust fraction",
        "torque fraction"
    };

    string outFileName = "p_";
    outFileName += to_string(p_pitch);
    outFileName += "_r_";
    outFileName += to_string(r_radius);
    outFileName += "_v_";
    outFileName += to_string(v_free_stream);
    outFileName += "_c_";
    outFileName += to_string(c_chord);
    outFileName += "_density_";
    outFileName += to_string(density);
    outFileName += ".CSV";

    // open file and check that it is open
    ofstream outFile;

    outFile.open(outFileName);

    if (!outFile.is_open()) {
        cout << "cannot create file:" << outFileName << endl;
    }

    // print parameter titles 
    for (int i = 0; i < sizeof(params) / sizeof(params[0]); i++) {
        outFile << params[i] << "," << flush;
    }

    outFile << endl;

    for (int i = 0; i < elements; i++) {
        outFile << record_block[i][0]
            << "," << record_block[i][1]
            << "," << record_block[i][2] * RAD_TO_DEG
            << "," << record_block[i][3] * RAD_TO_DEG
            << "," << record_block[i][4] * RAD_TO_DEG
            << "," << record_block[i][5]
            << "," << record_block[i][6]
            << "," << record_block[i][7]
            << "," << record_block[i][8]
            << "," << record_block[i][9]
            << "," << record_block[i][10]
            << "," << record_block[i][11]
            << "," << record_block[i][12]
            << "," << record_block[i][13]
            << "," << record_block[i][14]
            << flush;
        outFile << endl;
    }

    outFile << "thrust [N]: " << "," << thrust << "," << "torque [Nm]: " << "," << torque << "," << "efficiency: " << total_efficiency << endl;

    outFile.close();
}

void Propeller::calculateTotalForces()
{
   
    // set the a induction factors to zero for the initial iteration
    // becuase each element is close to each other we can use the results form the prevous element as the initial guess for the next

    a_axial = 0.0f;
    radial_induced_v = 0.0f;
    current_element_index = 0;
    float radial_step = r_radius/(float)elements;

    // loop through all of the elements
    for (int i = 0; i < elements; i++) {

        //std::cout << "current element: " << current_element_index << std::endl;
        SetChord();
        SetRadialDist();
        theta = pitch_angles[current_element_index];

        calculateBEM();
        // calculate torque fractions
       
        record_block[current_element_index][14] = pt*radial_step*r;

        // calculate force fractions
       
        record_block[current_element_index][13] = pn*radial_step; 

        current_element_index++;
    }

    // set the total forces to zero
    thrust = 0.0f;
    torque = 0.0f;

    // sum the forces
    for(int i = 0; i < elements; i++)
    {
        thrust += record_block[i][13];
        torque += record_block[i][14];
    }

    // normalize the force fractions
    for (int i = 0; i < elements; i++)
    {
        record_block[i][13] = record_block[i][13] / thrust;
        record_block[i][14] = record_block[i][14] / torque;
    }

    thrust = thrust;
    torque = torque;

    total_efficiency = thrust * v_free_stream / (torque * w_velocity);

    std::cout << "total thrust: " << thrust << " N" << std::endl;
    std::cout << "total torque: " << torque << " N m" << std::endl;
    std::cout << "total power: " << (torque * w_velocity) << " W" << std::endl;
    std::cout << "efficiency: " << total_efficiency << std::endl;

   
}

void Propeller::calculateBEM()
{
    BEM_iteration = 0;
    error_a_axial = 1.0f;
    error_a_tangential = 1.0f;

    while (((abs(error_a_axial) > target_error) || (abs(error_a_tangential) > target_error)) && (BEM_iteration < max_BEM_iterations))
    {
        BEM_iteration++;

        // calculate effective velocity
        v_effective = pow((axial_induced_v + v_free_stream), 2) + pow((w_velocity * r - radial_induced_v), 2);

        // calculate angle
        phi = atan((axial_induced_v + v_free_stream) / (w_velocity * r - radial_induced_v));
        
        // calculate CL and CD
        alpha = theta - phi;
        Set_CL_CD(alpha);

        // calculate new a_axial and a_tangential
        correction_f = N_blades * (r_radius - r) / (2.0f * r * sin(phi));
        correction_F = 2.0f * acos(exp(-correction_f)) / M_PI;
        if (correction_f <= 0) {
            correction_F = 1;
        }

        // calculate cn and ct
        cn = (CL*correction_F * cos(phi) - CD * sin(phi)) * 0.5 * density * v_effective * chord * N_blades;
        ct = (CL*correction_F * sin(phi) + CD * cos(phi)) * 0.5 * density * v_effective * chord * N_blades;

        // calculate induced velocities 
        float velocity_avg = sqrt(v_effective) * 4.0 * M_PI * r;
        axial_induced_v = cn / velocity_avg;
        radial_induced_v = ct / velocity_avg;

        axial_induced_v = axial_induced_v * 0.1 + last_axial_induced_v * 0.9;
        radial_induced_v = radial_induced_v * 0.1 + last_radial_induced_v * 0.9;

        // calculate new error
        error_a_axial = axial_induced_v - last_axial_induced_v;
        error_a_axial = abs(error_a_axial);
       
        error_a_tangential = abs(radial_induced_v - last_radial_induced_v)/radial_induced_v;
        error_a_tangential = abs(error_a_tangential);
        //std::cout << "error: " << error_a_axial << std::endl;

        // update last values
        last_axial_induced_v = axial_induced_v;
        last_radial_induced_v = radial_induced_v; 
    }

    if (BEM_iteration >= max_BEM_iterations) {
        std::cout << " did not converge" << std::endl;
    }
    else {
        //std::cout << "converged in: " << BEM_iteration << " iterations " << std::endl;
    }
    

    v_effective = pow((axial_induced_v + v_free_stream), 2) + pow((w_velocity * r - radial_induced_v), 2);
    pn = cn;
    pt = ct;
    cn = cn / (0.5 * v_effective * density * chord);
    ct = ct / (0.5 * v_effective * density * chord);

    // chord, radial position, velocity angle, pitch, angle of attack,a, a', cn, ct, F,pn,pt,v effective Tfraction, Mfraction
    record_block[current_element_index][0] = chord;
    record_block[current_element_index][1] = r;
    record_block[current_element_index][2] = phi;
    record_block[current_element_index][3] = theta;
    record_block[current_element_index][4] = alpha;
    record_block[current_element_index][5] = axial_induced_v;
    record_block[current_element_index][6] = radial_induced_v;
    record_block[current_element_index][7] = cn;
    record_block[current_element_index][8] = ct;
    record_block[current_element_index][9] = correction_F;
    record_block[current_element_index][10] = pn;
    record_block[current_element_index][11] = pt;
    record_block[current_element_index][12] = sqrt(v_effective);

}
void Propeller::SetRadialDist() 
{
    r = start_r + (r_radius-start_r) * current_element_index / (float)elements;
}
void Propeller::SetChord() 
{
    int subIndex = current_element_index % elements_per_design_point;
    int index = (current_element_index - subIndex) / elements_per_design_point;
    chord = chord_fractions[index] + (chord_fractions[index + 1] - chord_fractions[index]) * ((float)subIndex / elements_per_design_point);
    chord = chord * c_chord;
}

void Propeller::Set_CL_CD(float angle_of_attack)
{

    float lower_angle = -100.0f;
    float lower_CL = -100.0f;
    float lower_CD = 0.0f;
    float upper_CD = 0.0f;
    int lower_index = n_coefficients-1;
    float upper_angle = 100.0f;
    float upper_CL = 100.0f;
    int upper_index = 0;

    // start at the largest angle, step down, record when the angle is less than the angle of attack
    // this will correspond to the table angle just bellow the angle of attack
    while (lower_index >= 0 && (CL_CD_table[lower_index][0] > angle_of_attack) ) {
        lower_index--;
    }

    // if the angle of attack is graeter than the larges angle in the table then set CL to the endpoint
    if (lower_index == n_coefficients-1) 
    {
        CL = CL_CD_table[n_coefficients - 1][1];
        CD = CL_CD_table[n_coefficients - 1][2];
        return;
    }
    // if the angle is less than the lowest angle in the table then set the CL to the end point
    if (lower_index == -1) {
        CL = CL_CD_table[0][1];
        CD = CL_CD_table[0][2];
        return;
    }

    upper_index = lower_index + 1;
    upper_angle = CL_CD_table[upper_index][0];
    upper_CL = CL_CD_table[upper_index][1];
    lower_angle = CL_CD_table[lower_index][0];
    lower_CL = CL_CD_table[lower_index][1];
    lower_CD = CL_CD_table[lower_index][2];
    upper_CD = CL_CD_table[upper_index][2];

    CL = (upper_CL - (upper_angle - angle_of_attack) * (upper_CL - lower_CL) / (upper_angle - lower_angle));
    CD = (upper_CD - (upper_angle - angle_of_attack) * (upper_CD - lower_CD) / (upper_angle - lower_angle));

}

void Propeller::InitializeCoefficientTable()
{
    // formate {angle, CL, CD}

    int foil = 3;

    if (foil == 0)
    {
        // NACA 0009 CFD RE = 50000
             float CL_table_temp[25][3] = {
             {-90.0f,     0.0f,  4.3f},
             {-70.0f,  -1.2f,  3.725f},
             {-50.0f,  -1.6f,  1.885f},
             {-30.0f,       -1.0f,  0.74f},
             {-16.0f,       -0.6529f,  0.197f},
             {-14.0f,    -0.6851f,  0.1542f},
             {-12.0f,    -0.7357f,  0.1177f},
             {-10.0f,   -0.7821,  0.0537f},
             {-8.0f,      -0.7935f,  0.037722f},
             {-6.0f,      -0.6397f,  0.0236f},
             {-4.0f,      -0.4865f,  0.0129697f},
             {-2.0f,      -0.2470f,  0.00692511f},
             {0.0f,      0.0f,  0.00512f},
             {2.0f,     0.2470f,  0.00692511f},
             {4.0f,  0.4865f,  0.0129697f},
             {6.0f,  0.6397f,  0.0236f},
             {8.0f,  0.7935f,  0.037722f},
             {10.0f,       0.7821f,  0.0537f},
             {12.0f,    0.7357f,  0.11767f},
             {14.0f,    0.6851f,  0.1542f},
             {16.0f,   0.6529f,  0.197f},
             {30.0f,      1.0f,  0.74f},
             {50.0f,      1.6f,  1.885f},
             {70.0f,      1.2f,  3.725f},
             {90.0f,      0.0f,  4.3f}
        };
             for (int i = 0; i < n_coefficients; i++) {
                 CL_CD_table[i][0] = CL_table_temp[i][0] * M_PI / 180.0f;
                 CL_CD_table[i][1] = CL_table_temp[i][1];
                 CL_CD_table[i][2] = CL_table_temp[i][2];
             }
    }
    else if (foil == 1)
    {
        // PSU 94-097 Re = 50000
        float CL_table_temp[25][3] = {
            {-90.0f,     0.0f,  4.3f},
            {-70.0f,  -1.2f,  3.725f},
            {-50.0f,  -1.6f,  1.885f},
            {-30.0f,       -1.0f,  0.74f},
            {-16.0f,       -0.6529f,  0.197f},
            {-14.0f,    -0.6851f,  0.1542f},
            {-12.0f,    -0.7357f,  0.1177f},
            {-10.0f,   -0.5,  0.11f},
            {-8.0f,      -0.3597f,  0.10577f},
            {-6.0f,      -0.3688f,  0.07796f},
            {-4.0f,      -0.1104f,  0.03693f},
            {-2.0f,      0.1719f,  0.002304f},
            {0.0f,      0.4f,  0.02360f},
            {2.0f,     0.6246f,  0.02626f},
            {4.0f,  0.8485f,  0.02735f},
            {6.0f,  1.0478f,  0.02732f},
            {8.0f,  1.2055f,  0.03053f},
            {10.0f,       1.2711f,  0.04251f},
            {12.0f,    1.2778f,  0.06367f},
            {14.0f,    1.2399f,  0.09679f},
            {16.0f,   0.6529f,  0.197f},
            {30.0f,      1.0f,  0.74f},
            {50.0f,      1.6f,  1.885f},
            {70.0f,      1.2f,  3.725f},
            {90.0f,      0.0f,  4.3f}
        };
        for (int i = 0; i < n_coefficients; i++) {
            CL_CD_table[i][0] = CL_table_temp[i][0] * M_PI / 180.0f;
            CL_CD_table[i][1] = CL_table_temp[i][1];
            CL_CD_table[i][2] = CL_table_temp[i][2];
        }
    }
    else if (foil == 2)
    {
        // eppler 562 RE 50000
        float CL_table_temp[25][3] = {
            {-90.0f,     0.0f,  4.3f},
            {-70.0f,  -1.2f,  3.725f},
            {-50.0f,  -1.6f,  1.885f},
            {-30.0f,       -1.0f,  0.74f},
            {-16.0f,       -0.6529f,  0.197f},
            {-14.0f,    -0.6851f,  0.1542f},
            {-12.0f,    -0.7357f,  0.1177f},
            {-10.0f,   -0.5741f,  0.06385f},
            {-8.0f,      -0.6244f,  0.04130f},
            {-6.0f,      -0.4394f,  0.03044f},
            {-4.0f,      -0.1568f,  0.02978f},
            {-2.0f,      0.1256f,  0.02728f},
            {0.0f,      0.3946f,  0.02556f},
            {2.0f,     0.6217f,  0.02557f},
            {4.0f,  0.8284f,  0.02642f},
            {6.0f,  1.0294f,  0.03084f},
            {8.0f,  1.2008f,  0.03633f},
            {10.0f,       1.2989f,  0.04419f},
            {12.0f,    1.326f,  0.05682f},
            {14.0f,    1.2399f,  0.09679f},
            {16.0f,   0.6529f,  0.197f},
            {30.0f,      1.0f,  0.74f},
            {50.0f,      1.6f,  1.885f},
            {70.0f,      1.2f,  3.725f},
            {90.0f,      0.0f,  4.3f}
        };
        for (int i = 0; i < n_coefficients; i++) {
            CL_CD_table[i][0] = CL_table_temp[i][0] * M_PI / 180.0f;
            CL_CD_table[i][1] = CL_table_temp[i][1];
            CL_CD_table[i][2] = CL_table_temp[i][2];
        }
    }
    else if (foil == 3)
    {
        // NACA 0018 at RE = 50000
        float CL_table_temp[25][3] = {
            {-90.0f,     0.0f,  4.3f},
            {-70.0f,  -1.2f,  3.725f},
            {-50.0f,  -1.6f,  1.885f},
            {-30.0f,       -1.0f,  0.74f},
            {-16.0f,       -0.6529f,  0.197f},
            {-14.0f,    -0.6851f,  0.1542f},
            {-12.0f,    -1.0075f,  0.03656f},
            {-10.0f,   -0.9563f,  0.02851f},
            {-8.0f,      -0.9059f,  0.02426f},
            {-6.0f,      -0.7292f,  0.02113f},
            {-4.0f,      -0.4597f,  0.01866f},
            {-2.0f,      -0.2221f,  0.01686f},
            {0.0f,      0.0f,  0.01616f},
            {2.0f,     0.2221f,  0.01686f},
            {4.0f,  0.4597f,  0.01866f},
            {6.0f,  0.7292f,  0.02113f},
            {8.0f,  0.9059f,  0.02426f},
            {10.0f,       0.9563f,  0.02851f},
            {12.0f,    1.0075f,  0.03656f},
            {14.0f,    1.2399f,  0.09679f},
            {16.0f,   0.6529f,  0.197f},
            {30.0f,      1.0f,  0.74f},
            {50.0f,      1.6f,  1.885f},
            {70.0f,      1.2f,  3.725f},
            {90.0f,      0.0f,  4.3f}
        };
        for (int i = 0; i < n_coefficients; i++) {
            CL_CD_table[i][0] = CL_table_temp[i][0] * M_PI / 180.0f;
            CL_CD_table[i][1] = CL_table_temp[i][1];
            CL_CD_table[i][2] = CL_table_temp[i][2];
        }
    }
    else if (foil == 4)
        {
        // Eppler 423 at RE = 50000
        float CL_table_temp[25][3] = {
            {-90.0f,     0.0f,  4.3f},
            {-70.0f,  -1.2f,  3.725f},
            {-50.0f,  -1.6f,  1.885f},
            {-30.0f,       -1.0f,  0.74f},
            {-16.0f,       -0.6529f,  0.197f},
            {-14.0f,    -0.2321f,  0.19512f},
            {-12.0f,    -0.2722f,  0.18666f},
            {-10.0f,   -0.2001f,  0.16971f},
            {-8.0f,      -0.1581f,  0.15567f},
            {-6.0f,      -0.3635f,  0.15935f},
            {-4.0f,      -0.3717f,  0.14689f},
            {-2.0f,      -0.2851f,  0.13051f},
            {0.0f,      0.0827f,  0.11398f},
            {2.0f,     0.1180f,  0.10382f},
            {4.0f,  0.5620f,  0.11051f},
            {6.0f,  0.7055f,  0.12349f},
            {8.0f,  0.8443f,  0.14132f},
            {10.0f,       0.9301f,  0.16028f},
            {12.0f,    1.0332f,  0.18206f},
            {14.0f,    1.0984f,  0.20147f},
            {16.0f,   0.6529f,  0.197f},
            {30.0f,      1.0f,  0.74f},
            {50.0f,      1.6f,  1.885f},
            {70.0f,      1.2f,  3.725f},
            {90.0f,      0.0f,  4.3f}
        };
        for (int i = 0; i < n_coefficients; i++) {
            CL_CD_table[i][0] = CL_table_temp[i][0] * M_PI / 180.0f;
            CL_CD_table[i][1] = CL_table_temp[i][1];
            CL_CD_table[i][2] = CL_table_temp[i][2];
        }
    }
    else
    {
        // PSU 94-097
        float CL_table_temp[25][3] = {
            {-90.0f,     0.0f,  4.3f},
            {-70.0f,  -1.2f,  3.725f},
            {-50.0f,  -1.6f,  1.885f},
            {-30.0f,       -1.0f,  0.74f},
            {-16.0f,       -0.6529f,  0.197f},
            {-14.0f,    -0.6851f,  0.1542f},
            {-12.0f,    -0.7357f,  0.1177f},
            {-10.0f,   -0.5,  0.11f},
            {-8.0f,      -0.3597f,  0.10577f},
            {-6.0f,      -0.3688f,  0.07796f},
            {-4.0f,      -0.1104f,  0.03693f},
            {-2.0f,      0.1719f,  0.002304f},
            {0.0f,      0.4f,  0.02360f},
            {2.0f,     0.6246f,  0.02626f},
            {4.0f,  0.8485f,  0.02735f},
            {6.0f,  1.0478f,  0.02732f},
            {8.0f,  1.2055f,  0.03053f},
            {10.0f,       1.2711f,  0.04251f},
            {12.0f,    1.2778f,  0.06367f},
            {14.0f,    1.2399f,  0.09679f},
            {16.0f,   0.6529f,  0.197f},
            {30.0f,      1.0f,  0.74f},
            {50.0f,      1.6f,  1.885f},
            {70.0f,      1.2f,  3.725f},
            {90.0f,      0.0f,  4.3f}
        };
        for (int i = 0; i < n_coefficients; i++) {
            CL_CD_table[i][0] = CL_table_temp[i][0] * M_PI / 180.0f;
            CL_CD_table[i][1] = CL_table_temp[i][1];
            CL_CD_table[i][2] = CL_table_temp[i][2];
        }
    }
   
    


    
}

Propeller::Propeller(float max_chord, float start_r_in, float free_stream_v, float rotational_w, float pitch_offset_in, float pitch, float radius_R, float number_blades, float airDensity)
{
    c_chord = max_chord;
    start_r = start_r_in;
    v_free_stream = free_stream_v;
    w_velocity = rotational_w;
    pitch_offset = pitch_offset_in;
    p_pitch = pitch;
    r_radius = radius_R;
    N_blades = number_blades;
    density = airDensity;

    InitializeChordFractions();
    InitializePitchAngles();
    InitializeCoefficientTable();
}

void Propeller::InitializeChordFractions() 
{
    chord_fractions[0] = 1.0f;
    chord_fractions[1] = 1.0f;
    chord_fractions[2] = 1.0f;
    chord_fractions[3] = 1.0f;
    chord_fractions[4] = 1.0f;
    chord_fractions[5] = 1.0f;
    chord_fractions[6] = 0.65f;
    chord_fractions[7] = 0.42f;
    chord_fractions[8] = 0.276f;
    chord_fractions[9] = 0.01f;

    float longest_chord = 0.0f;

    for (int i = 0; i < n_design_points; i++) {
        if (chord_fractions[i] > longest_chord)
        {
            longest_chord = chord_fractions[i];
        }
    }

    for (int i = 0; i < n_design_points; i++) {
        chord_fractions[i] = chord_fractions[i] / longest_chord;
    }
}

void Propeller::InitializePitchAngles() 
{
    for (int i = 0; i < elements; i++)
    {
        pitch_angles[i] = atan( p_pitch / ( (start_r + (float)i * r_radius/(float)elements )*2.0f*M_PI)) + pitch_offset;
    }
}


int main()
{
    float c_chord = 0.05f; // the maximum chord in [m]
    float start_r = 0.01f;
    float v_free_stream = 10.0f; // the free stream velocity in [m/s]
    float w_velocity = 200.0f; // the rotational velocity in [rads/s]
    float pitch_offset = 5.0f * M_PI / 180.0f;
    float p_pitch = 0.2f; // the distance the propeller travels in one turn [m]
    float r_radius = 0.5f; // the maximum radius of the propeller blade [m]
    float N_blades = 2.0f; // the number of blades [rads * deg * strain units]
    float density = 1.2f; // the density of the air [kg/m^3]

    Propeller propeller = Propeller(c_chord,start_r, v_free_stream, w_velocity, pitch_offset, p_pitch, r_radius, N_blades, density);
    propeller.calculateTotalForces();
    propeller.CreateBestPropeller(5, 200);
}

