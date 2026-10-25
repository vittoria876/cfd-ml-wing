import argparse
import shutil
import numpy as np
from pathlib import Path

# ---- Inputs (change them from the command line) ----
ap = argparse.ArgumentParser(description="Set up a NACA 0012 simpleFoam case")
ap.add_argument("--alpha", type=float, required=True, help="angle of attack [deg]")
ap.add_argument("--model", default="SST", choices=["SST", "SA", "SSTLM"],
                help="SST (kOmegaSST), SA (SpalartAllmaras), SSTLM (kOmegaSSTLM, transition)")
ap.add_argument("--U", type=float, default=52.0, help="freestream speed [m/s]")
ap.add_argument("--nu", type=float, default=8.67e-6, help="kinematic viscosity [m2/s]")
ap.add_argument("--mach", type=float, default=0.15, help="Mach number (for k, omega)")
ap.add_argument("--iters", type=int, default=1500, help="end of stage 1 (first order)")
ap.add_argument("--mesh", default="../cases/naca0012", help="case containing the mesh")
ap.add_argument("--name", default=None, help="case name prefix (default: naca0012 / sa / sstlm)")
args = ap.parse_args()

ras_model = {"SST": "kOmegaSST", "SA": "SpalartAllmaras", "SSTLM": "kOmegaSSTLM"}[args.model]
name = args.name or {"SST": "naca0012", "SA": "sa", "SSTLM": "sstlm"}[args.model]
turb = {"SST": ["k", "omega"], "SA": ["nuTilda"],
        "SSTLM": ["k", "omega", "ReThetat", "gammaInt"]}[args.model]

# ---- Derived values ----
a = np.radians(args.alpha)
Ux, Uy = args.U * np.cos(a), args.U * np.sin(a)
vec = f"({Ux:.8g} {Uy:.8g} 0)"
lift_dir = f"({-np.sin(a):.8g} {np.cos(a):.8g} 0)"   # perpendicular to the flow
drag_dir = f"({np.cos(a):.8g} {np.sin(a):.8g} 0)"    # along the flow
c_snd = args.U / args.mach                           # speed of sound
k_inf = 9e-9 * c_snd**2                              # NASA TMR SST farfield
w_inf = 1e-6 * c_snd**2 / args.nu
nut_sst = k_inf / w_inf
nuTilda_inf = 3.0 * args.nu                          # NASA TMR SA farfield: nuTilda/nu = 3
nut_sa = nuTilda_inf * 27.0 / (27.0 + 7.1**3)        # nut = nuTilda * fv1(chi = 3)
Tu = 100 * np.sqrt(2 * k_inf / 3) / args.U           # freestream turbulence intensity [%]
ReTheta_inf = 1173.51 - 589.428 * Tu + 0.2196 / Tu**2   # Langtry-Menter correlation (Tu <= 1.3%)

# ---- Fresh case folder with a copy of the mesh ----
case = Path(f"../cases/{name}_a{args.alpha:g}")
if case.exists():
    shutil.rmtree(case)
for d in ("0", "constant", "system"):
    (case / d).mkdir(parents=True)
shutil.copytree(Path(args.mesh) / "constant" / "polyMesh",
                case / "constant" / "polyMesh")
(case / "case.foam").touch()

def write(rel, body, cls="dictionary"):
    path = case / rel
    obj = path.name.split(".")[0]          # fvSchemes.2nd -> fvSchemes
    header = ("FoamFile\n{\n    version 2.0;\n    format  ascii;\n"
              f"    class   {cls};\n    object  {obj};\n}}\n\n")
    path.write_text(header + body)

def field(dims, internal, airfoil, farfield):
    return (f"dimensions {dims};\n\ninternalField uniform {internal};\n\n"
            "boundaryField\n{\n"
            f"    airfoil      {{ {airfoil} }}\n"
            f"    farfield     {{ {farfield} }}\n"
            "    frontAndBack { type empty; }\n}\n")

def inlet_outlet(v):
    return f"type inletOutlet; inletValue uniform {v:.6g}; value uniform {v:.6g};"

# ---- 0/: initial and boundary conditions ----
write("0/U", field("[0 1 -1 0 0 0 0]", vec, "type noSlip;",
      f"type freestreamVelocity; freestreamValue uniform {vec}; value uniform {vec};"),
      "volVectorField")
write("0/p", field("[0 2 -2 0 0 0 0]", 0, "type zeroGradient;",
      "type freestreamPressure; freestreamValue uniform 0; value uniform 0;"),
      "volScalarField")

if args.model == "SA":
    write("0/nuTilda", field("[0 2 -1 0 0 0 0]", f"{nuTilda_inf:.6g}",
          "type fixedValue; value uniform 0;", inlet_outlet(nuTilda_inf)), "volScalarField")
    nut_inf = nut_sa
else:
    write("0/k", field("[0 2 -2 0 0 0 0]", f"{k_inf:.6g}",
          "type fixedValue; value uniform 1e-10;", inlet_outlet(k_inf)), "volScalarField")
    write("0/omega", field("[0 0 -1 0 0 0 0]", f"{w_inf:.6g}",
          f"type omegaWallFunction; value uniform {w_inf:.6g};", inlet_outlet(w_inf)),
          "volScalarField")
    nut_inf = nut_sst
if args.model == "SSTLM":
    write("0/ReThetat", field("[0 0 0 0 0 0 0]", f"{ReTheta_inf:.6g}",
          "type zeroGradient;", inlet_outlet(ReTheta_inf)), "volScalarField")
    write("0/gammaInt", field("[0 0 0 0 0 0 0]", 1,
          "type zeroGradient;", inlet_outlet(1.0)), "volScalarField")

write("0/nut", field("[0 2 -1 0 0 0 0]", f"{nut_inf:.6g}",
      "type nutLowReWallFunction; value uniform 0;",
      f"type calculated; value uniform {nut_inf:.6g};"), "volScalarField")

# ---- constant/: fluid and turbulence model ----
write("constant/transportProperties",
      f"transportModel Newtonian;\n\nnu {args.nu:.6g};\n")
write("constant/turbulenceProperties",
      f"simulationType RAS;\n\nRAS\n{{\n    RASModel    {ras_model};\n"
      "    turbulence  on;\n    printCoeffs on;\n}\n")

# ---- system/: run control ----
write("system/controlDict", f"""application     simpleFoam;
startFrom       latestTime;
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
        fields          (U p {' '.join(turb)});
    }}
}}
""")

# ---- system/: schemes (stage 1 first order, stage 2 second order) ----
second_order_fields = ["U"] + [f for f in turb if f in ("k", "omega", "nuTilda")]

def fv_schemes(second_order):
    def conv(f):
        if second_order and f in second_order_fields:
            return f"bounded Gauss linearUpwind grad({f})"
        return "bounded Gauss upwind"           # transition fields stay first order
    grad = "\n".join(f"    grad({f})".ljust(24) + "cellLimited Gauss linear 1;"
                     for f in second_order_fields)
    div = "\n".join(f"    div(phi,{f})".ljust(24) + conv(f) + ";" for f in ["U"] + turb)
    return f"""ddtSchemes      {{ default steadyState; }}

gradSchemes
{{
    default         Gauss linear;
{grad}
}}

divSchemes
{{
    default         none;
{div}
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}}

laplacianSchemes     {{ default Gauss linear limited corrected 0.5; }}
interpolationSchemes {{ default linear; }}
snGradSchemes        {{ default limited corrected 0.5; }}
wallDist             {{ method meshWave; }}
"""

write("system/fvSchemes", fv_schemes(False))       # stage 1
write("system/fvSchemes.2nd", fv_schemes(True))    # stage 2

# ---- system/: solvers and relaxation (stage 1 SIMPLE, stage 2 SIMPLEC) ----
def fv_solution(stage2):
    tg = "|".join(turb)
    consistent = "\n    consistent      yes;" if stage2 else ""
    if stage2:
        relax = f'fields          {{ p 1; }}\n    equations       {{ U 0.9; "({tg})" 0.7; }}'
    else:
        relax = f'fields          {{ p 0.3; }}\n    equations       {{ U 0.5; "({tg})" 0.5; }}'
    return f"""solvers
{{
    p
    {{
        solver          GAMG;
        smoother        GaussSeidel;
        tolerance       1e-7;
        relTol          0.1;
    }}
    "(U|{tg})"
    {{
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-8;
        relTol          0.1;
    }}
}}

SIMPLE
{{{consistent}
    nNonOrthogonalCorrectors 1;
    residualControl
    {{
        p               1e-6;
        U               1e-7;
        "({tg})"        1e-7;
    }}
}}

relaxationFactors
{{
    {relax}
}}
"""

write("system/fvSolution", fv_solution(False))       # stage 1
write("system/fvSolution.2nd", fv_solution(True))    # stage 2

print(f"Case written:  {case}  (model {ras_model})")
print(f"alpha = {args.alpha:g} deg, U = ({Ux:.4f}, {Uy:.4f}) m/s")
if args.model == "SA":
    print(f"nuTilda_inf = {nuTilda_inf:.4g} m2/s (= 3 nu)")
else:
    print(f"k_inf = {k_inf:.4g} m2/s2, omega_inf = {w_inf:.4g} 1/s, nut/nu = {nut_sst / args.nu:.4f}")
if args.model == "SSTLM":
    print(f"Tu = {Tu:.3f} %, ReThetat_inf = {ReTheta_inf:.1f}")
print(f"Stage 1: first order, until iteration {args.iters}")
