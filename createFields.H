
Info<< "Reading field T\n" << endl;
volScalarField T
(
  IOobject
  (
   "T",
   runTime.timeName(),
   mesh,
   IOobject::MUST_READ,
   IOobject::AUTO_WRITE
  ),
  mesh
);

Info<< "Reading volume\n" << endl;
volScalarField volume
(
    IOobject
	(
		"volume",
		runTime.timeName(),
		mesh,
		IOobject::NO_READ,
		IOobject::AUTO_WRITE
	),
	mesh,
	scalar(0.0)
);
volume.internalField() = mesh.V(); 

Info<< "Reading field p_rgh\n" << endl;
volScalarField p_rgh
(
    IOobject
    (
        "p_rgh",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"


Info<< "Creating phaseChangeTwoPhaseMixture\n" << endl;
autoPtr<phaseChangeTwoPhaseMixture> mixture =
    phaseChangeTwoPhaseMixture::New(U, phi);


volScalarField& alpha1(mixture->alpha1());
volScalarField& alpha2(mixture->alpha2());
volScalarField& alpha3(mixture->alpha3());

const dimensionedScalar& rho1 = mixture->rho1();
const dimensionedScalar& rho2 = mixture->rho2();
const dimensionedScalar& rho3 = mixture->rho3();
const dimensionedScalar& cp1 = mixture->cp1(); 
const dimensionedScalar& cp2 = mixture->cp2();
const dimensionedScalar& cp3 = mixture->cp3();

dimensionedScalar D23(mixture->lookup("D23"));

// Need to store rho for ddt(rho, U)
volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT
    ),
    alpha1*rho1 + alpha2*rho2 + alpha3*rho3,
    alpha1.boundaryField().types()
);
rho.oldTime();

Info<< "Reading / calculating rho*cp\n" << endl;
// Need to store rhoCp for ddt(rhoCp, T) 
    volScalarField rhoCp 
    ( 
        IOobject 
        ( 
            "rhoCp", 
            runTime.timeName(), 
            mesh, 
            IOobject::READ_IF_PRESENT 
        ), 
        alpha1*rho1*cp1 + alpha2*rho2*cp2 + alpha3*rho3*cp3, 
        alpha1.boundaryField().types() 
    ); 
    rhoCp.oldTime(); 

Info<< "Reading / calculating rho*phi*cp\n" << endl;
    surfaceScalarField rhoCpPhi 
    ( 
        IOobject 
        ( 
            "rhoCpPhi", 
            runTime.timeName(), 
            mesh, 
            IOobject::NO_READ, 
            IOobject::NO_WRITE 
        ), 
        fvc::interpolate(rhoCp)*phi 
    );

// Mass flux
// Initialisation does not matter because rhoPhi is reset after the
// alpha solution before it is used in the U equation.
surfaceScalarField rhoPhi
(
    IOobject
    (
        "rhoPhi",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    rho1*phi
);


// Construct interface from alpha1 distribution
threePhaseInterfaceProperties interface(alpha1, alpha2, alpha3, U, mixture());

// Construct incompressible turbulence model
autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, mixture)
);

#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"

volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    p_rgh + rho*gh
);

label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell
(
    p,
    p_rgh,
    pimple.dict(),
    pRefCell,
    pRefValue
);

if (p_rgh.needReference())
{
    p += dimensionedScalar
    (
        "p",
        p.dimensions(),
        pRefValue - getRefCellValue(p, pRefCell)
    );
    p_rgh = p - rho*gh;
}

mesh.setFluxRequired(p_rgh.name());
mesh.setFluxRequired(alpha2.name());
