
IOdictionary transportPropertiesDict
    (
        IOobject
        (
            "transportProperties",
            U.time().constant(),
            U.db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    
MRF.correctBoundaryVelocity(U);
dimensionedVector U2("U2",dimensionSet(0,1,-1,0,0,0,0),vector(0,0,0));
dimensionedScalar L("L",dimensionSet(0,1,0,0,0,0,0),1);
dimensionedScalar nu(transportPropertiesDict.subDict("plastic").subDict("CrossPowerLawCoeffs").lookup("nu0"));
double x1[50000]={0.0};
double x2[50000]={0.0};
double y1[50000]={0.0};
double y2[50000]={0.0};
double z1[50000]={0.0};
double z2[50000]={0.0};
double zx=0.002;
dimensionedScalar Res("Res",dimensionSet(0,0,0,0,0,0,0),0.0);
dimensionedScalar dsv("dsv",dimensionSet(0,2,-1,0,0,0,0),1e-4);
int i=0;
int j;
int z=0;
    fvVectorMatrix UEqn
    (
         fvm::ddt(rho, U) + fvm::div(rhoPhi, U)
      + MRF.DDt(rho, U)
      + turbulence->divDevRhoReff(rho, U)
     ==
        fvOptions(rho, U)
    );

    UEqn.relax();

    fvOptions.constrain(UEqn);

forAll(alpha1,celli)
{
    if(alpha1[celli] > 0.1 && alpha1[celli] < 0.3)
    {
     U2.value()=U[celli];
     x1[i]=mesh.C()[celli].component(vector::X);
     y1[i]=mesh.C()[celli].component(vector::Y);
     z1[i]=mesh.C()[celli].component(vector::Z);
     i=i+1;
    }
    else
    {
    if(alpha1[celli] > 0.7 && alpha1[celli] < 0.9)
    {
     x2[z]=mesh.C()[celli].component(vector::X);
     y2[z]=mesh.C()[celli].component(vector::Y);
     z2[z]=mesh.C()[celli].component(vector::Z);
     z=z+1;
   for(int w=0;w<=z;w++)
{
   for(j=0;j<=i;j++)
   {if(x1[j]==x2[w]&&y1[j]==y2[w]&& mag(z1[j]-z2[w])<zx)
    {
    Res=dsv*mag(U2.value()-U[celli])/nu;
    fvVectorMatrix UEqn
    (
         fvm::ddt(rho, U) + fvm::div(rhoPhi, U)
      + MRF.DDt(rho, U)
      + turbulence->divDevRhoReff(rho, U)
     ==
        alpha2*rho2*mag(U2-U)*(U2-U)/L*pos(1-alpha1)*(-neg(alpha1-0))
    );

    UEqn.relax();

    fvOptions.constrain(UEqn);
    }
   }
}
    }
    }
}
    if (pimple.momentumPredictor())
    {
        solve
        (
            UEqn
         ==
            fvc::reconstruct
            (
                (
                    interface.surfaceTensionForce()
                  - ghf*fvc::snGrad(rho)
                  - fvc::snGrad(p_rgh)
                ) * mesh.magSf()
            )
        );

        fvOptions.correct(U);
    }
