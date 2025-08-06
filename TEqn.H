surfaceScalarField kappaf =mixture->kappaf();
dimensionedScalar Er("reacting",dimensionSet(0,2,-2,0,0,0,0),4.0e05);
Pair<tmp<volScalarField> > vDotAlphal =mixture->vDotAlphal();
const volScalarField& vDotvAlphal = vDotAlphal[1]();

fvScalarMatrix TEqn
(
	fvm::ddt(rhoCp,T)
	+ fvm::div(rhoCpPhi,T)
	- fvm::laplacian(kappaf,T)
        - Er*rho1*vDotvAlphal
);

TEqn.solve();
