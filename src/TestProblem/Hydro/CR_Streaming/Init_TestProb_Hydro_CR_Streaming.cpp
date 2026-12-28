#include "GAMER.h"



// initial conditions
// =======================================================================================
#define CR_IC_TRIANGLE      0     // triangular Ec profile
#define CR_IC_GAUSSIAN      1     // Gaussian Ec profile
#define CR_IC_RING          2     // Ec arc in a circular B field
#define CR_IC_TOPHAT        3     // top-hat Ec profile
#define CR_IC_CLOUD         4     // dense cloud
#define CR_IC_WAVE          5     // sinusoidal Ec
#define CR_IC_SOUNDWAVE     6     // CR-modified sound wave
#define CR_IC_SHOCKTUBE     7     // left/right states
#define CR_IC_COLLIDE       8     // converging flows

// user boundary conditions
#define CR_BC_FIXED         0     // ghost zones = initial condition
#define CR_BC_GRAD_OUTFLOW  1     // gradient-preserving CR outflow (x faces)
#define CR_BC_INJECTION     2     // fixed Ec and reflected CR flux (-x face)


// problem-specific global variables
// =======================================================================================
static int    CR_Streaming_Test;           // initial condition (CR_IC_*)
static int    CR_Streaming_Ndim;           // dimensionality of the radial Ec profiles (triangle/Gaussian/top-hat)
static int    CR_Streaming_Dir;            // axis of the flow, the 1D radial profiles, and the sound wave
                                           // (0/1/2 = x/y/z; 3 = (1,1,1) for the sound wave only)
static int    CR_Streaming_BC;             // user boundary condition (CR_BC_*)
static double CR_Streaming_B_theta;        // polar angle of B from +z (deg)
static double CR_Streaming_B_phi;          // azimuthal angle of B from +x (deg)
static double CR_Streaming_FlowV;          // flow velocity along CR_Streaming_Dir (inflow speed for converging flows)
static double CR_Streaming_Rho0;           // background gas density
static double CR_Streaming_Rho1;           // cloud density
static double CR_Streaming_Pgas0;          // background gas pressure
static double CR_Streaming_Ec0;            // background CR energy density
static double CR_Streaming_Ec1;            // CR energy density amplitude (injected Ec for CR_BC_INJECTION)
static double CR_Streaming_Pos;            // x position of the cloud or the discontinuity
static double CR_Streaming_Width;          // size of the triangle/Gaussian/top-hat/cloud
static double CR_Streaming_dV;             // velocity amplitude of the sound wave
static double CR_Streaming_RhoL;           // left/right states of the shock tube
static double CR_Streaming_RhoR;
static double CR_Streaming_PgasL;
static double CR_Streaming_PgasR;
static double CR_Streaming_EcL;
static double CR_Streaming_EcR;
static int    CR_Streaming_FcInit;         // initial Fc of the converging flows: 1 = advective (4/3)*v*Ec, 0 = zero

static double CR_Streaming_Axis[3];        // unit vector along CR_Streaming_Dir
static double CR_Streaming_BDir[3];        // unit vector along the uniform B field
// =======================================================================================


// problem-specific function prototypes
#if ( MODEL == HYDRO  &&  defined CR_TWOMOMENT )
void SetGridIC( real fluid[], const double x, const double y, const double z, const double Time,
                const int lv, double AuxArray[] );
void UserBC( real Array[], const int ArraySize[], real fluid[], const int NVar_Flu,
             const int GhostSize, const int idx[], const double pos[], const double Time,
             const int lv, const int TFluVarIdxList[], double AuxArray[] );
bool Flag_CR_Streaming( const int i, const int j, const int k, const int lv, const int PID, const double *Threshold );
#endif



//-------------------------------------------------------------------------------------------------------
// Function    :  Validate
// Description :  Validate the compilation flags and runtime parameters for this test problem
//
// Note        :  None
//
// Parameter   :  None
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Validate()
{

   if ( MPI_Rank == 0 )    Aux_Message( stdout, "   Validating test problem %d ...\n", TESTPROB_ID );


// errors
#  if ( MODEL != HYDRO )
   Aux_Error( ERROR_INFO, "MODEL != HYDRO !!\n" );
#  endif

#  ifndef CR_TWOMOMENT
   Aux_Error( ERROR_INFO, "CR_TWOMOMENT must be enabled !!\n" );
#  endif

#  ifndef MHD
   Aux_Error( ERROR_INFO, "MHD must be enabled (CR streaming/diffusion is field-aligned) !!\n" );
#  endif

#  if ( EOS != EOS_GAMMA )
   Aux_Error( ERROR_INFO, "EOS must be EOS_GAMMA !!\n" );
#  endif

#  ifdef CR_DIFFUSION
   Aux_Error( ERROR_INFO, "CR_DIFFUSION must be disabled !!\n" );
#  endif

   if ( OPT__FLAG_USER  &&  OPT__FLAG_USER_NUM != 2 )
      Aux_Error( ERROR_INFO, "OPT__FLAG_USER_NUM (%d) != 2 when enabling OPT__FLAG_USER !!\n", OPT__FLAG_USER_NUM );


// warnings


   if ( MPI_Rank == 0 )    Aux_Message( stdout, "   Validating test problem %d ... done\n", TESTPROB_ID );

} // FUNCTION : Validate



#if ( MODEL == HYDRO  &&  defined CR_TWOMOMENT )
//-------------------------------------------------------------------------------------------------------
// Function    :  LoadInputTestProb
// Description :  Read problem-specific runtime parameters from Input__TestProb and store them in HDF5 snapshots (Data_*)
//
// Note        :  1. Invoked by SetParameter() to read parameters
//                2. Invoked by Output_DumpData_Total_HDF5() using the function pointer Output_HDF5_InputTest_Ptr to store parameters
//
// Parameter   :  load_mode      : Mode for loading parameters
//                                 --> LOAD_READPARA    : Read parameters from Input__TestProb
//                                     LOAD_HDF5_OUTPUT : Store parameters in HDF5 snapshots
//                ReadPara       : Data structure for reading parameters (used with LOAD_READPARA)
//                HDF5_InputTest : Data structure for storing parameters in HDF5 snapshots (used with LOAD_HDF5_OUTPUT)
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void LoadInputTestProb( const LoadParaMode_t load_mode, ReadPara_t *ReadPara, HDF5_Output_t *HDF5_InputTest )
{

#  ifndef SUPPORT_HDF5
   if ( load_mode == LOAD_HDF5_OUTPUT )   Aux_Error( ERROR_INFO, "please turn on SUPPORT_HDF5 in the Makefile for load_mode == LOAD_HDF5_OUTPUT !!\n" );
#  endif

   if ( load_mode == LOAD_READPARA     &&  ReadPara       == NULL )   Aux_Error( ERROR_INFO, "load_mode == LOAD_READPARA and ReadPara == NULL !!\n" );
   if ( load_mode == LOAD_HDF5_OUTPUT  &&  HDF5_InputTest == NULL )   Aux_Error( ERROR_INFO, "load_mode == LOAD_HDF5_OUTPUT and HDF5_InputTest == NULL !!\n" );

// add parameters in the following format:
// --> note that VARIABLE, DEFAULT, MIN, and MAX must have the same data type
// --> some handy constants (e.g., NoMin_int, Eps_float, ...) are defined in "include/ReadPara.h"
// --> LOAD_PARA() is defined in "include/TestProb.h"
// *********************************************************************************************************************************
// LOAD_PARA( load_mode, "KEY_IN_THE_FILE",      &VARIABLE,                 DEFAULT,          MIN,              MAX               );
// *********************************************************************************************************************************
   LOAD_PARA( load_mode, "CR_Streaming_Test",    &CR_Streaming_Test,        0,                0,                8                 );
   LOAD_PARA( load_mode, "CR_Streaming_Ndim",    &CR_Streaming_Ndim,        -1,               -1,               3                 );
   LOAD_PARA( load_mode, "CR_Streaming_Dir",     &CR_Streaming_Dir,         0,                0,                3                 );
   LOAD_PARA( load_mode, "CR_Streaming_BC",      &CR_Streaming_BC,          -1,               -1,               2                 );
   LOAD_PARA( load_mode, "CR_Streaming_B_theta", &CR_Streaming_B_theta,     NoDef_double,     NoMin_double,     NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_B_phi",   &CR_Streaming_B_phi,       NoDef_double,     NoMin_double,     NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_FlowV",   &CR_Streaming_FlowV,       0.0,              NoMin_double,     NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_Rho0",    &CR_Streaming_Rho0,        NoDef_double,     Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_Rho1",    &CR_Streaming_Rho1,        1.0,              Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_Pgas0",   &CR_Streaming_Pgas0,       NoDef_double,     Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_Ec0",     &CR_Streaming_Ec0,         NoDef_double,     0.0,              NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_Ec1",     &CR_Streaming_Ec1,         NoDef_double,     0.0,              NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_Pos",     &CR_Streaming_Pos,         NoDef_double,     NoMin_double,     NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_Width",   &CR_Streaming_Width,       NoDef_double,     Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_dV",      &CR_Streaming_dV,          1.0e-6,           NoMin_double,     NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_RhoL",    &CR_Streaming_RhoL,        1.0,              Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_RhoR",    &CR_Streaming_RhoR,        0.2,              Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_PgasL",   &CR_Streaming_PgasL,       6.7e4,            Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_PgasR",   &CR_Streaming_PgasR,       2.4e2,            Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_EcL",     &CR_Streaming_EcL,         3.9e5,            0.0,              NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_EcR",     &CR_Streaming_EcR,         7.2e2,            0.0,              NoMax_double      );
   LOAD_PARA( load_mode, "CR_Streaming_FcInit",  &CR_Streaming_FcInit,      1,                0,                1                 );

} // FUNCTION : LoadInputTestProb



//-------------------------------------------------------------------------------------------------------
// Function    :  SetDefault
// Description :  Assign the default value to a parameter not set in Input__TestProb
//
// Parameter   :  Para  : Target parameter
//                Value : Default value
//
// Return      :  Para
//-------------------------------------------------------------------------------------------------------
static void SetDefault( double &Para, const double Value )
{
   if ( Para == NoDef_double )   Para = Value;
} // FUNCTION : SetDefault



//-------------------------------------------------------------------------------------------------------
// Function    :  SinDeg/CosDeg
// Description :  Sine and cosine of an angle in degrees
//
// Note        :  CosDeg() is evaluated by SinDeg() so that cos(90) = 0 and cos(45) = sin(45) hold exactly
//
// Parameter   :  Deg : Angle in degrees
//
// Return      :  sin(Deg) or cos(Deg)
//-------------------------------------------------------------------------------------------------------
static double SinDeg( const double Deg )    { return std::sin( Deg*M_PI/180.0 ); }
static double CosDeg( const double Deg )    { return SinDeg( 90.0 - Deg );       }



//-------------------------------------------------------------------------------------------------------
// Function    :  SetParameter
// Description :  Load and set the problem-specific runtime parameters
//
// Note        :  1. Filename is set to "Input__TestProb" by default
//                2. Major tasks in this function:
//                   (1) load the problem-specific runtime parameters
//                   (2) set the problem-specific derived parameters
//                   (3) reset other general-purpose parameters if necessary
//                   (4) make a note of the problem-specific parameters
//                3. Must call EoS_Init() before calling any other EoS routine
//
// Parameter   :  None
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void SetParameter()
{

   if ( MPI_Rank == 0 )    Aux_Message( stdout, "   Setting runtime parameters ...\n" );


// (1) load the problem-specific runtime parameters
// (1-1) read parameters from Input__TestProb
   const char FileName[] = "Input__TestProb";
   ReadPara_t *ReadPara  = new ReadPara_t;

   LoadInputTestProb( LOAD_READPARA, ReadPara, NULL );

   ReadPara->Read( FileName );

   delete ReadPara;

// (1-2) set the default values
   switch ( CR_Streaming_Test )
   {
      case CR_IC_TRIANGLE  : SetDefault( CR_Streaming_Ec0,   1.0             );
                             SetDefault( CR_Streaming_Ec1,   1.0             );
                             break;

      case CR_IC_GAUSSIAN  : SetDefault( CR_Streaming_Ec0,   0.0             );
                             SetDefault( CR_Streaming_Width, 1.0/sqrt(40.0)  );
                             break;

      case CR_IC_RING      : SetDefault( CR_Streaming_Ec0,   10.0            );
                             SetDefault( CR_Streaming_Ec1,   2.0             );
                             break;

      case CR_IC_TOPHAT    : SetDefault( CR_Streaming_Ec0,   0.1             );
                             SetDefault( CR_Streaming_Ec1,   99.9            );
                             SetDefault( CR_Streaming_Width, 0.02            );
                             SetDefault( CR_Streaming_Pgas0, (GAMMA-1.0)*2.5 );
                             if ( CR_Streaming_Ndim < 0 )  CR_Streaming_Ndim = 2;
                             break;

      case CR_IC_CLOUD     : SetDefault( CR_Streaming_Rho0,  0.1             );
                             SetDefault( CR_Streaming_Ec0,   1.0e-6          );
                             SetDefault( CR_Streaming_Ec1,   3.0             );
                             SetDefault( CR_Streaming_Pos,   200.0           );
                             SetDefault( CR_Streaming_Width, 25.0            );
                             if ( CR_Streaming_BC < 0 )  CR_Streaming_BC = CR_BC_INJECTION;
                             break;

      case CR_IC_WAVE      : SetDefault( CR_Streaming_Ec0,   20.0            );
                             SetDefault( CR_Streaming_Ec1,   10.0            );
                             break;

      case CR_IC_SOUNDWAVE : SetDefault( CR_Streaming_Ec0,   3.0             );
                             break;
   } // switch ( CR_Streaming_Test )

   SetDefault( CR_Streaming_Rho0,  1.0                );
   SetDefault( CR_Streaming_Pgas0, 1.0                );
   SetDefault( CR_Streaming_Ec0,   1.0                );
   SetDefault( CR_Streaming_Ec1,   1.0                );
   SetDefault( CR_Streaming_Pos,   amr->BoxCenter[0]  );
   SetDefault( CR_Streaming_Width, 1.0                );

   if ( CR_Streaming_Ndim < 0 )  CR_Streaming_Ndim = 1;
   if ( CR_Streaming_BC   < 0 )  CR_Streaming_BC   = CR_BC_FIXED;

   const bool Radial   = ( CR_Streaming_Test == CR_IC_TRIANGLE  ||  CR_Streaming_Test == CR_IC_GAUSSIAN  ||
                           CR_Streaming_Test == CR_IC_TOPHAT );
   const bool SetAngle = ( CR_Streaming_B_theta != NoDef_double  ||  CR_Streaming_B_phi != NoDef_double );


// (1-3) check the runtime parameters
   if ( CR_Streaming_Ndim == 0 )
      Aux_Error( ERROR_INFO, "CR_Streaming_Ndim must be 1, 2, or 3 (or -1 for the default) !!\n" );

   if ( CR_Streaming_Dir != 0  &&  !Radial  &&  CR_Streaming_Test != CR_IC_SOUNDWAVE )
      Aux_Error( ERROR_INFO, "CR_Streaming_Dir (%d) must be 0 for CR_Streaming_Test = %d !!\n",
                 CR_Streaming_Dir, CR_Streaming_Test );

   if ( CR_Streaming_Dir == 3  &&  CR_Streaming_Test != CR_IC_SOUNDWAVE )
      Aux_Error( ERROR_INFO, "CR_Streaming_Dir = 3 is only supported for CR_Streaming_Test = %d (sound wave) !!\n",
                 CR_IC_SOUNDWAVE );

   if ( SetAngle  &&  ( CR_Streaming_B_theta == NoDef_double  ||  CR_Streaming_B_phi == NoDef_double ) )
      Aux_Error( ERROR_INFO, "CR_Streaming_B_theta and CR_Streaming_B_phi must be set together !!\n" );

   if ( SetAngle  &&  ( CR_Streaming_Test == CR_IC_RING  ||  CR_Streaming_Test == CR_IC_SOUNDWAVE ) )
      Aux_Error( ERROR_INFO, "CR_Streaming_B_theta/B_phi are not supported for CR_Streaming_Test = %d !!\n",
                 CR_Streaming_Test );

   if ( CR_Streaming_Test == CR_IC_COLLIDE  &&
        ( CR_Streaming_BC != CR_BC_FIXED  ||  OPT__BC_FLU[0] != BC_FLU_USER  ||  OPT__BC_FLU[1] != BC_FLU_USER ) )
      Aux_Error( ERROR_INFO, "CR_Streaming_Test = %d must set CR_Streaming_BC = %d and OPT__BC_FLU_XM/XP = %d !!\n",
                 CR_Streaming_Test, CR_BC_FIXED, BC_FLU_USER );

   if ( CR_Streaming_BC == CR_BC_INJECTION  &&
        ( OPT__BC_FLU[0] != BC_FLU_USER  ||  OPT__BC_FLU[1] == BC_FLU_USER ) )
      Aux_Error( ERROR_INFO, "CR_Streaming_BC = %d must set OPT__BC_FLU_XM = %d and OPT__BC_FLU_XP != %d !!\n",
                 CR_Streaming_BC, BC_FLU_USER, BC_FLU_USER );

// the gas in the ghost zones is fixed to the initial condition
   if ( CR_Streaming_BC == CR_BC_GRAD_OUTFLOW  &&
        ( CR_Streaming_Test == CR_IC_CLOUD  ||  CR_Streaming_Test == CR_IC_SHOCKTUBE  ||
          CR_Streaming_Test == CR_IC_SOUNDWAVE  ||  CR_SOURCE ) )
      Aux_Error( ERROR_INFO, "CR_Streaming_BC = %d requires a uniform gas with CR_SOURCE = 0 !!\n", CR_Streaming_BC );

   if ( CR_Streaming_BC != CR_BC_FIXED )
      for (int f=2; f<6; f++)
         if ( OPT__BC_FLU[f] == BC_FLU_USER )
            Aux_Error( ERROR_INFO, "OPT__BC_FLU[%d] = %d is only supported on the x faces for CR_Streaming_BC = %d !!\n",
                       f, BC_FLU_USER, CR_Streaming_BC );


// (2) set the problem-specific derived parameters
   for (int d=0; d<3; d++)
      CR_Streaming_Axis[d] = ( CR_Streaming_Dir == 3 ) ? 1.0/sqrt(3.0) : ( CR_Streaming_Dir == d ) ? 1.0 : 0.0;

   if ( SetAngle )
   {
      CR_Streaming_BDir[0] = SinDeg( CR_Streaming_B_theta )*CosDeg( CR_Streaming_B_phi );
      CR_Streaming_BDir[1] = SinDeg( CR_Streaming_B_theta )*SinDeg( CR_Streaming_B_phi );
      CR_Streaming_BDir[2] = CosDeg( CR_Streaming_B_theta );
   }
   else
   {
      for (int d=0; d<3; d++)    CR_Streaming_BDir[d] = CR_Streaming_Axis[d];

//    store the angles of the adopted direction
      CR_Streaming_B_theta = acos ( CR_Streaming_BDir[2] )*180.0/M_PI;
      CR_Streaming_B_phi   = atan2( CR_Streaming_BDir[1], CR_Streaming_BDir[0] )*180.0/M_PI;
   }


// (3) reset other general-purpose parameters
//     --> a helper macro PRINT_RESET_PARA is defined in Macro.h
   const long   End_Step_Default = __INT_MAX__;
   const double End_T_Default    = __FLT_MAX__;

   if ( END_STEP < 0 ) {
      END_STEP = End_Step_Default;
      PRINT_RESET_PARA( END_STEP, FORMAT_LONG, "" );
   }

   if ( END_T < 0.0 ) {
      END_T = End_T_Default;
      PRINT_RESET_PARA( END_T, FORMAT_REAL, "" );
   }

// output a line along the 1D axis
   const bool Is1D = ( ( Radial  &&  CR_Streaming_Ndim == 1 )    ||  CR_Streaming_Test == CR_IC_CLOUD      ||
                       CR_Streaming_Test == CR_IC_WAVE           ||  CR_Streaming_Test == CR_IC_SHOCKTUBE  ||
                       CR_Streaming_Test == CR_IC_COLLIDE );

   if ( Is1D  &&  OPT__OUTPUT_PART != OUTPUT_X + CR_Streaming_Dir )
   {
      OPT__OUTPUT_PART = OUTPUT_X + CR_Streaming_Dir;
      PRINT_RESET_PARA( OPT__OUTPUT_PART, FORMAT_INT, "" );
   }

   if ( CR_Streaming_BC == CR_BC_GRAD_OUTFLOW )
      for (int f=0; f<2; f++)
         if ( OPT__BC_FLU[f] != BC_FLU_USER )
         {
            OPT__BC_FLU[f] = BC_FLU_USER;
            PRINT_RESET_PARA( OPT__BC_FLU[f], FORMAT_INT, "(gradient-preserving CR outflow BC)" );
         }


// (4) make a note
   if ( MPI_Rank == 0 )
   {
      Aux_Message( stdout, "=============================================================================\n" );
      Aux_Message( stdout, "  test problem ID        = %d\n",     TESTPROB_ID            );
      Aux_Message( stdout, "  CR_Streaming_Test      = %d\n",     CR_Streaming_Test      );
      Aux_Message( stdout, "  CR_Streaming_Ndim      = %d\n",     CR_Streaming_Ndim      );
      Aux_Message( stdout, "  CR_Streaming_Dir       = %d\n",     CR_Streaming_Dir       );
      Aux_Message( stdout, "  CR_Streaming_BC        = %d\n",     CR_Streaming_BC        );
      Aux_Message( stdout, "  CR_Streaming_B_theta   = %14.7e\n", CR_Streaming_B_theta   );
      Aux_Message( stdout, "  CR_Streaming_B_phi     = %14.7e\n", CR_Streaming_B_phi     );
      Aux_Message( stdout, "  CR_Streaming_FlowV     = %14.7e\n", CR_Streaming_FlowV     );
      Aux_Message( stdout, "  CR_Streaming_Rho0      = %14.7e\n", CR_Streaming_Rho0      );
      Aux_Message( stdout, "  CR_Streaming_Rho1      = %14.7e\n", CR_Streaming_Rho1      );
      Aux_Message( stdout, "  CR_Streaming_Pgas0     = %14.7e\n", CR_Streaming_Pgas0     );
      Aux_Message( stdout, "  CR_Streaming_Ec0       = %14.7e\n", CR_Streaming_Ec0       );
      Aux_Message( stdout, "  CR_Streaming_Ec1       = %14.7e\n", CR_Streaming_Ec1       );
      Aux_Message( stdout, "  CR_Streaming_Pos       = %14.7e\n", CR_Streaming_Pos       );
      Aux_Message( stdout, "  CR_Streaming_Width     = %14.7e\n", CR_Streaming_Width     );
      Aux_Message( stdout, "  CR_Streaming_dV        = %14.7e\n", CR_Streaming_dV        );
      Aux_Message( stdout, "  CR_Streaming_RhoL      = %14.7e\n", CR_Streaming_RhoL      );
      Aux_Message( stdout, "  CR_Streaming_RhoR      = %14.7e\n", CR_Streaming_RhoR      );
      Aux_Message( stdout, "  CR_Streaming_PgasL     = %14.7e\n", CR_Streaming_PgasL     );
      Aux_Message( stdout, "  CR_Streaming_PgasR     = %14.7e\n", CR_Streaming_PgasR     );
      Aux_Message( stdout, "  CR_Streaming_EcL       = %14.7e\n", CR_Streaming_EcL       );
      Aux_Message( stdout, "  CR_Streaming_EcR       = %14.7e\n", CR_Streaming_EcR       );
      Aux_Message( stdout, "  CR_Streaming_FcInit    = %d\n",     CR_Streaming_FcInit    );
      Aux_Message( stdout, "=============================================================================\n" );
   }


   if ( MPI_Rank == 0 )    Aux_Message( stdout, "   Setting runtime parameters ... done\n" );

} // FUNCTION : SetParameter



//-------------------------------------------------------------------------------------------------------
// Function    :  SetGridIC
// Description :  Set the problem-specific initial condition on grids
//
// Note        :  1. This function may also be used to estimate the numerical errors when OPT__OUTPUT_USER is enabled
//                   --> In this case, it should provide the analytical solution at the given "Time"
//                2. This function will be invoked by multiple OpenMP threads when OPENMP is enabled
//                   (unless OPT__INIT_GRID_WITH_OMP is disabled)
//                   --> Please ensure that everything here is thread-safe
//                3. Even when DUAL_ENERGY is adopted for HYDRO, one does NOT need to set the dual-energy variable here
//                   --> It will be calculated automatically
//                4. For MHD, do NOT add magnetic energy (i.e., 0.5*B^2) to fluid[ENGY] here
//                   --> It will be added automatically later
//
// Parameter   :  fluid    : Fluid field to be initialized
//                x/y/z    : Physical coordinates
//                Time     : Physical time
//                lv       : Target refinement level
//                AuxArray : Auxiliary array
//
// Return      :  fluid
//-------------------------------------------------------------------------------------------------------
void SetGridIC( real fluid[], const double x, const double y, const double z, const double Time,
                const int lv, double AuxArray[] )
{

   const double pos[3] = { x, y, z };
   const double dx     = x - amr->BoxCenter[0];
   const double dy     = y - amr->BoxCenter[1];
   const double dz     = z - amr->BoxCenter[2];

// squared distance from the box center for the radial profiles
   const double r2     = ( CR_Streaming_Ndim == 1 ) ? SQR( pos[CR_Streaming_Dir] - amr->BoxCenter[CR_Streaming_Dir] )
                       : ( CR_Streaming_Ndim == 2 ) ? SQR(dx) + SQR(dy)
                                                    : SQR(dx) + SQR(dy) + SQR(dz);

   double Dens = CR_Streaming_Rho0;
   double Pgas = CR_Streaming_Pgas0;
   double cr_E = CR_Streaming_Ec0;
   double cr_F1 = 0.0;                             // reduced CR flux Fc/CR_VMAX along x
   double Vel  = CR_Streaming_FlowV;               // velocity along CR_Streaming_Axis

   switch ( CR_Streaming_Test )
   {
      case CR_IC_TRIANGLE :
      {
//       Ec = Ec0 + Ec1*max( 1 - r/Width, 0 )   (Jiang & Oh 2018, Sec 4.1.1)
         cr_E += CR_Streaming_Ec1*FMAX( 1.0 - sqrt(r2)/CR_Streaming_Width, 0.0 );
         break;
      }

      case CR_IC_GAUSSIAN :
      {
//       Ec = Ec0 + Ec1*exp( -(r/Width)^2 )     (Jiang & Oh 2018, Sec 4.1.1, 4.1.2, 4.1.4, and 4.1.5)
         cr_E += CR_Streaming_Ec1*exp( -( 1.0/SQR(CR_Streaming_Width) )*r2 );
         break;
      }

      case CR_IC_RING :
      {
//       Ec = Ec0 + Ec1 in 0.5 < r < 0.7 and |phi| < pi/12, else Ec0   (Jiang & Oh 2018, Sec 4.1.5)
         const double r   = sqrt( SQR(dx) + SQR(dy) );
         const double phi = atan2( dy, dx );
         if ( r > 0.5  &&  r < 0.7  &&  fabs(phi) < M_PI/12.0 )    cr_E += CR_Streaming_Ec1;
         break;
      }

      case CR_IC_TOPHAT :
      {
//       Ec = Ec0 + Ec1 in r < Width, else Ec0   (Jiang & Oh 2018, Sec 4.2.3)
         if ( sqrt(r2) < CR_Streaming_Width )   cr_E += CR_Streaming_Ec1;
         break;
      }

      case CR_IC_CLOUD :
      {
//       rho = Rho0 + (Rho1-Rho0)*[1+tanh((x-Pos)/Width)]*[1+tanh((Pos-x)/Width)]   (Jiang & Oh 2018, Eq. 24)
         const double t1 = 1.0 + tanh( (x - CR_Streaming_Pos)/CR_Streaming_Width );
         const double t2 = 1.0 + tanh( (CR_Streaming_Pos - x)/CR_Streaming_Width );
         Dens += ( CR_Streaming_Rho1 - CR_Streaming_Rho0 )*t1*t2;
         break;
      }

      case CR_IC_WAVE :
      {
//       Ec = Ec0 + Ec1*sin( pi*(x-xc) )        (Jiang & Oh 2018, Sec 4.2.1)
         cr_E += CR_Streaming_Ec1*sin( M_PI*dx );
         break;
      }

      case CR_IC_SOUNDWAVE :
      {
//       linear wave with cs^2 = ( GAMMA*Pgas0 + gamma_cr*Pcr0 )/Rho0, where Pcr0 = Ec0/3 and gamma_cr = 4/3
         const bool   Diag     = ( CR_Streaming_Dir == 3 );
         const double gamma_cr = 4.0/3.0;
         const double cs       = sqrt( ( GAMMA*CR_Streaming_Pgas0 + gamma_cr*CR_Streaming_Ec0/3.0 )/CR_Streaming_Rho0 );
         const double WaveL    = Diag ? amr->BoxSize[0]/sqrt(3.0) : amr->BoxSize[CR_Streaming_Dir];
         const double r        = Diag ? ( x + y + z )/sqrt(3.0) : pos[CR_Streaming_Dir];
         const double wave     = sin( 2.0*M_PI/WaveL*r );
         const double delta    = CR_Streaming_dV/cs*wave;          // relative density perturbation
         Dens *= 1.0 + delta;
         Vel  += CR_Streaming_dV*wave;
         Pgas *= 1.0 + delta*GAMMA;
         cr_E *= 1.0 + delta*gamma_cr;
         break;
      }

      case CR_IC_SHOCKTUBE :
      {
//       left state for x < Pos, right state for x > Pos, and their average at x = Pos
         const double wL = ( x < CR_Streaming_Pos ) ? 1.0 : ( x > CR_Streaming_Pos ) ? 0.0 : 0.5;
         const double wR = 1.0 - wL;
         Dens = wL*CR_Streaming_RhoL  + wR*CR_Streaming_RhoR;
         Pgas = wL*CR_Streaming_PgasL + wR*CR_Streaming_PgasR;
         cr_E = wL*CR_Streaming_EcL   + wR*CR_Streaming_EcR;
         break;
      }

      case CR_IC_COLLIDE :
      {
//       velocity +/-FlowV on the two sides of x = Pos   (Jiang & Oh 2018, Sec 4.2.2)
         if ( !( x < CR_Streaming_Pos ) )    Vel = -CR_Streaming_FlowV;
//       CR_F1 stores Fc/CR_VMAX
         if ( CR_Streaming_FcInit == 1 )     cr_F1 = (4.0/3.0)*Vel*cr_E/CR_VMAX;
         break;
      }

      default :
         Aux_Error( ERROR_INFO, "unsupported CR_Streaming_Test (%d) !!\n", CR_Streaming_Test );
   } // switch ( CR_Streaming_Test )


// momentum
   const double MomX = Dens*( Vel*CR_Streaming_Axis[0] );
   const double MomY = Dens*( Vel*CR_Streaming_Axis[1] );
   const double MomZ = Dens*( Vel*CR_Streaming_Axis[2] );
   const double Pres = Pgas;  // gas pressure only

   const double Eint = EoS_DensPres2Eint_CPUPtr( Dens, Pres, fluid+NCOMP_FLUID, EoS_AuxArray_Flt,
                                                 EoS_AuxArray_Int, h_EoS_Table );
   const double Etot = Hydro_ConEint2Etot( Dens, MomX, MomY, MomZ, Eint, 0.0 );   // do NOT include magnetic energy here

// CR fields
   fluid[CR_E ] = cr_E;
   fluid[CR_F1] = cr_F1;
   fluid[CR_F2] = 0.0;
   fluid[CR_F3] = 0.0;

// gas fields
   fluid[DENS] = Dens;
   fluid[MOMX] = MomX;
   fluid[MOMY] = MomY;
   fluid[MOMZ] = MomZ;
   fluid[ENGY] = Etot;

} // FUNCTION : SetGridIC



#ifdef MHD
//-------------------------------------------------------------------------------------------------------
// Function    :  SetBFieldIC
// Description :  Set the problem-specific initial condition of magnetic field
//
// Note        :  1. This function will be invoked by multiple OpenMP threads when OPENMP is enabled
//                   (unless OPT__INIT_GRID_WITH_OMP is disabled)
//                   --> Please ensure that everything here is thread-safe
//
// Parameter   :  magnetic : Array to store the output magnetic field
//                x/y/z    : Target physical coordinates
//                Time     : Target physical time
//                lv       : Target refinement level
//                AuxArray : Auxiliary array
//
// Return      :  magnetic
//-------------------------------------------------------------------------------------------------------
void SetBFieldIC( real magnetic[], const double x, const double y, const double z, const double Time,
                  const int lv, double AuxArray[] )
{

   if ( CR_Streaming_Test == CR_IC_RING )
   {
//    B = ( -(y-yc), (x-xc) )/r   (Jiang & Oh 2018, Sec 4.1.5)
//    --> discrete curl of Az = -r, which gives div(B) = 0 to round-off
      const double xc = amr->BoxCenter[0];
      const double yc = amr->BoxCenter[1];
      const double dh = amr->dh[lv];               // each B component is set at its own face center
#     define CR_RING_AZ( X, Y )  ( -sqrt( SQR((X)-xc) + SQR((Y)-yc) ) )
      magnetic[MAGX] =  ( CR_RING_AZ( x, y+0.5*dh ) - CR_RING_AZ( x, y-0.5*dh ) ) / dh;
      magnetic[MAGY] = -( CR_RING_AZ( x+0.5*dh, y ) - CR_RING_AZ( x-0.5*dh, y ) ) / dh;
      magnetic[MAGZ] = 0.0;
#     undef CR_RING_AZ
   }

   else
   {
//    uniform field with |B| = 1
      magnetic[MAGX] = CR_Streaming_BDir[0];
      magnetic[MAGY] = CR_Streaming_BDir[1];
      magnetic[MAGZ] = CR_Streaming_BDir[2];
   }

} // FUNCTION : SetBFieldIC
#endif // #ifdef MHD



//-------------------------------------------------------------------------------------------------------
// Function    :  UserBC
// Description :  User boundary conditions selected by CR_Streaming_BC
//
// Note        :  1. Linked to the function pointer "BC_User_Ptr"
//                2. CR_BC_FIXED        : ghost zones = initial condition
//                   CR_BC_GRAD_OUTFLOW : x faces only; gas = initial condition, Ec linearly extrapolated from the
//                                        last two active cells, Fc copied from the last active cell
//                   CR_BC_INJECTION    : -x face only; gas = initial condition, Ec = CR_Streaming_Ec1,
//                                        Fc_x = -Fc_x of the adjacent active cell, Fc_y = Fc_z = 0
//
// Parameter   :  Array          : Array to store the prepared data including ghost zones
//                ArraySize      : Size of Array including the ghost zones on each side
//                fluid          : Fluid fields to be set
//                NVar_Flu       : Number of fluid variables to be prepared
//                GhostSize      : Number of ghost zones
//                idx            : Array indices
//                pos            : Physical coordinates
//                Time           : Physical time
//                lv             : Refinement level
//                TFluVarIdxList : List recording the target fluid variable indices
//                AuxArray       : Auxiliary array
//
// Return      :  fluid
//-------------------------------------------------------------------------------------------------------
void UserBC( real Array[], const int ArraySize[], real fluid[], const int NVar_Flu,
             const int GhostSize, const int idx[], const double pos[], const double Time,
             const int lv, const int TFluVarIdxList[], double AuxArray[] )
{

   SetGridIC( fluid, pos[0], pos[1], pos[2], Time, lv, AuxArray );

   if ( CR_Streaming_BC == CR_BC_FIXED )   return;


// map the prepared 1D "Array" to 4D [NVar_Flu][k][j][i]
// --> slot v of "Array" stores the field TFluVarIdxList[v]
   typedef real (*vla)[ ArraySize[2] ][ ArraySize[1] ][ ArraySize[0] ];
   vla Array3D = ( vla )Array;

// the two active cells nearest to the x face
   const bool MinusX = ( idx[0] < GhostSize );
   const int  i_last = MinusX ? GhostSize     : ArraySize[0] - GhostSize - 1;
   const int  i_next = MinusX ? GhostSize + 1 : ArraySize[0] - GhostSize - 2;
   const int  ndepth = MinusX ? GhostSize - idx[0] : idx[0] - i_last;   // 1, 2, ... outward from the boundary

   real Ec_last = 0.0, Ec_next = 0.0, Fc1 = 0.0, Fc2 = 0.0, Fc3 = 0.0;
   for (int v=0; v<NVar_Flu; v++)
   {
      const int f = TFluVarIdxList[v];
      if      ( f == CR_E  ) { Ec_last = Array3D[v][ idx[2] ][ idx[1] ][i_last];
                               Ec_next = Array3D[v][ idx[2] ][ idx[1] ][i_next]; }
      else if ( f == CR_F1 )   Fc1     = Array3D[v][ idx[2] ][ idx[1] ][i_last];
      else if ( f == CR_F2 )   Fc2     = Array3D[v][ idx[2] ][ idx[1] ][i_last];
      else if ( f == CR_F3 )   Fc3     = Array3D[v][ idx[2] ][ idx[1] ][i_last];
   }

   if ( CR_Streaming_BC == CR_BC_GRAD_OUTFLOW )
   {
      const real CR_EC_TINY = (real)1.0e-30;
      fluid[CR_E ] = FMAX( Ec_last + (real)ndepth*( Ec_last - Ec_next ), CR_EC_TINY );
      fluid[CR_F1] = Fc1;
      fluid[CR_F2] = Fc2;
      fluid[CR_F3] = Fc3;
   }

   else // CR_BC_INJECTION
   {
      fluid[CR_E ] = CR_Streaming_Ec1;
      fluid[CR_F1] = -Fc1;
      fluid[CR_F2] = 0.0;
      fluid[CR_F3] = 0.0;
   }

} // FUNCTION : UserBC
#endif // #if ( MODEL == HYDRO  &&  defined CR_TWOMOMENT )



//-------------------------------------------------------------------------------------------------------
// Function    :  Init_TestProb_Hydro_CR_Streaming
// Description :  Test problem initializer
//
// Note        :  None
//
// Parameter   :  None
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Init_TestProb_Hydro_CR_Streaming()
{

   if ( MPI_Rank == 0 )    Aux_Message( stdout, "%s ...\n", __FUNCTION__ );


// validate the compilation flags and runtime parameters
   Validate();


#  if ( MODEL == HYDRO  &&  defined CR_TWOMOMENT )
// set the problem-specific runtime parameters
   SetParameter();


// procedure to enable a problem-specific function:
// 1. define a user-specified function (example functions are given below)
// 2. declare its function prototype on the top of this file
// 3. set the corresponding function pointer below to the new problem-specific function
// 4. enable the corresponding runtime option in "Input__Parameter"
//    --> for instance, enable OPT__OUTPUT_USER for Output_User_Ptr
   Init_Function_User_Ptr            = SetGridIC;
#  ifdef MHD
   Init_Function_BField_User_Ptr     = SetBFieldIC;
#  endif
#  ifdef SUPPORT_HDF5
   Output_HDF5_InputTest_Ptr         = LoadInputTestProb;
#  endif

// spherical-shell refinement (see Flag_CR_Streaming())
   Flag_User_Ptr                     = Flag_CR_Streaming;

// applied to the faces with OPT__BC_FLU_* = BC_FLU_USER
   BC_User_Ptr                       = UserBC;
#  ifdef MHD
   BC_BField_User_Ptr                = SetBFieldIC;
#  endif
#  endif // #if ( MODEL == HYDRO  &&  defined CR_TWOMOMENT )


   if ( MPI_Rank == 0 )    Aux_Message( stdout, "%s ... done\n", __FUNCTION__ );

} // FUNCTION : Init_TestProb_Hydro_CR_Streaming
