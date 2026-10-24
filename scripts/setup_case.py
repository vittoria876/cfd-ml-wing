import argparse
import shutil
import numpy as np
from pathlib import Path

# ---- Inputs (change them from the command line) ----
ap = argparse.ArgumentParser(description="Set up a NACA 0012 simpleFoam case")
ap.add_argument("--alpha", type=float, required=True, help="angle of attack [deg]")
ap.add_argument("--U", type=float, default=52.0, help="freestream speed [m/s]")
ap.add_argument("--nu", type=float, default=8.67e-6, help="kinematic viscosity [m2/s]")
ap.add_argument("--mach", type=float, default=0.15, help="Mach number (for k, omega)")
ap.add_argument("--iters", type=int, default=6000, help="maximum iterations")
ap.add_argument("--mesh", default="../cases/naca0012", help="case containing the mesh")
ap.add_argument("--name", default="naca0012", help="case name prefix")
args = ap.parse_args()

# ---- Derived values ----
a = np.radians(args.alpha)
Ux, Uy = args.U * np.cos(a), args.U * np.sin(a)
vec = f"({Ux:.8g} {Uy:.8g} 0)"
lift_dir = f"({-np.sin(a):.8g} {np.cos(a):.8g} 0)"   # perpendicular to the flow
drag_dir = f"({np.cos(a):.8g} {np.sin(a):.8g} 0)"    # along the flow
c_snd = args.U / args.mach                           # speed of sound
k_inf = 9e-9 * c_snd**2                              # NASA TMR SST farfield
w_inf = 1e-6 * c_snd**2 / args.nu
nut_inf = k_inf / w_inf

# ---- Fresh case folder with a copy of the mesh ----
case = Path(f"../cases/{args.name}_a{args.alpha:g}")
if case.exists():
    shutil.rmtree(case)
for d in ("0", "constant", "system"):
    (case / d).mkdir(parents=True)
shutil.copytree(Path(args.mesh) / "constant" / "polyMesh",
                case / "constant" / "polyMesh")
(case / "case.foam").touch()

def write(rel, body, cls="dictionary"):
    path = case / rel
    header = ("FoamFile\n{\n    version 2.0;\n    format  ascii;\n"
              f"    class   {cls};\n    object  {path.name};\n}}\n\n")
    path.write_text(header + body)

def field(dims, internal, airfoil, farfield):
    return (f"dimensions {dims};\n\ninternalField uniform {internal};\n\n"
            "boundaryField\n{\n"
            f"    airfoil      {{ {airfoil} }}\n"
            f"    farfield     {{ {farfield} }}\n"
            "    frontAndBack { type empty; }\n}\n")

# ---- 0/: initial and boundary conditions ----
write("0/U", field("[0 1 -1 0 0 0 0]", vec,
      "type noSlip;",
      f"type freestreamVelocity; freestreamValue uniform {vec}; value uniform {vec};"),
      "volVectorField")
write("0/p", field("[0 2 -2 0 0 0 0]", 0,
      "type zeroGradient;",
      "type freestreamPressure; freestreamValue uniform 0; value uniform 0;"),
      "volScalarField")
write("0/k", field("[0 2 -2 0 0 0 0]", f"{k_inf:.6g}",
      "type fixedValue; value uniform 1e-10;",
      f"type inletOutlet; inletValue uniform {k_inf:.6g}; value uniform {k_inf:.6g};"),
      "volScalarField")
write("0/omega", field("[0 0 -1 0 0 0 0]", f"{w_inf:.6g}",
      f"type omegaWallFunction; value uniform {w_inf:.6g};",
      f"type inletOutlet; inletValue uniform {w_inf:.6g}; value uniform {w_inf:.6g};"),
      "volScalarField")
write("0/nut", field("[0 2 -1 0 0 0 0]", f"{nut_inf:.6g}",
      "type nutLowReWallFunction; value uniform 0;",
      f"type calculated; value uniform {nut_inf:.6g};"),
      "volScalarField")

# ---- constant/: fluid and turbulence model ----
write("constant/transportProperties",
      f"transportModel Newtonian;\n\nnu {args.nu:.6g};\n")
write("constant/turbulenceProperties",
      "simulationType RAS;\n\nRAS\n{\n    RASModel    kOmegaSST;\n"
      "    turbulence  on;\n    printCoeffs on;\n}\n")

# ---- system/: run control, schemes, solvers ----
write("system/controlDict", f"""application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {args.iters};
deltaT          1;
writeControl    timeStep;
writeInterval   500;
purgeWrite      2;
writeFormat     ascii;
writePrecision  8;
timeFormat      general;
runTimeModifiable true;

functions
{{
    forceCoeffs1
    {{
        type            forceCoeffs;
        libs            (forces);
        writeControl    timeStep;
        writeInterval   1;
        patches         (airfoil);
        rho             rhoInf;
        rhoInf          1;
        CofR            (0.25 0 0);
        liftDir         {lift_dir};
        dragDir         {drag_dir};
        pitchAxis       (0 0 1);
        magUInf         {args.U};
        lRef            1;
        Aref            1;
    }}
    yPlus1
    {{
        type            yPlus;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
    }}
    residuals
    {{
        type            solverInfo;
        libs            (utilityFunctionObjects);
        fields          (U p k omega);
    }}
}}
""")

write("system/fvSchemes", """ddtSchemes      { default steadyState; }

gradSchemes
{
    default         Gauss linear;
    grad(U)         cellLimited Gauss linear 1;
    grad(k)         cellLimited Gauss linear 1;
    grad(omega)     cellLimited Gauss linear 1;
}

divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind grad(U);
    div(phi,k)      bounded Gauss linearUpwind grad(k);
    div(phi,omega)  bounded Gauss linearUpwind grad(omega);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}

laplacianSchemes     { default Gauss linear limited corrected 0.5; }
interpolationSchemes { default linear; }
snGradSchemes        { default limited corrected 0.5; }
wallDist             { method meshWave; }
""")

write("system/fvSolution", """solvers
{
    p
    {
        solver          GAMG;
        smoother        GaussSeidel;
        tolerance       1e-7;
        relTol          0.1;
    }
    "(U|k|omega)"
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-8;
        relTol          0.1;
    }
}

SIMPLE
{
    nNonOrthogonalCorrectors 1;
    residualControl
    {
        p               1e-6;
        U               1e-7;
        "(k|omega)"     1e-7;
    }
}

relaxationFactors
{
    fields          { p 0.3; }
    equations       { U 0.7; "(k|omega)" 0.7; }
}
""")

print(f"Case written:  {case}")
print(f"alpha = {args.alpha:g} deg, U = ({Ux:.4f}, {Uy:.4f}) m/s")
print(f"k_inf = {k_inf:.4g} m2/s2, omega_inf = {w_inf:.4g} 1/s, "
      f"nut/nu = {nut_inf / args.nu:.4f}")

write("system/fvSolution.2nd", """solvers
{
    p
    {
        solver          GAMG;
        smoother        GaussSeidel;
        tolerance       1e-7;
        relTol          0.1;
    }
    "(U|k|omega)"
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-8;
        relTol          0.1;
    }
}

SIMPLE
{
    consistent      yes;
    nNonOrthogonalCorrectors 1;
    residualControl
    {
        p               1e-6;
        U               1e-7;
        "(k|omega)"     1e-7;
    }
}

relaxationFactors
{
    fields          { p 1; }
    equations       { U 0.9; "(k|omega)" 0.7; }
}
""")
