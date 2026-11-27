//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
/// \file PrimaryGeneratorAction.cc
/// \brief Implementation of the B1::PrimaryGeneratorAction class

#include "PrimaryGeneratorAction.hh"

#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include "G4PhysicalConstants.hh"
#include <cmath>

namespace B1
{

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

PrimaryGeneratorAction::PrimaryGeneratorAction()
{
  G4int n_particle = 1;
  fParticleGun = new G4ParticleGun(n_particle);

  // default particle kinematic
  G4ParticleTable* particleTable = G4ParticleTable::GetParticleTable();
  G4String particleName;
  G4ParticleDefinition* particle = particleTable->FindParticle(particleName = "gamma");
  fParticleGun->SetParticleDefinition(particle);
  fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., 1.));
  fParticleGun->SetParticleEnergy(1. * MeV);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
  delete fParticleGun;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event)
{
    const G4double R = 100.0 * mm;
    const G4double H = 100.0 * mm;

    // Place the primary 10 micrometers upstream
    // of its intended boundary crossing.
    const G4double offset = 0.01 * mm;

    const G4double wallArea =
        4.0 * CLHEP::pi * R * H;

    const G4double capArea =
        CLHEP::pi * R * R;

    const G4double totalArea =
        wallArea + 2.0 * capArea;

    const G4double surface =
        G4UniformRand() * totalArea;

    G4ThreeVector position;
    G4ThreeVector inward;
    G4ThreeVector tangent1;
    G4ThreeVector tangent2;

    if (surface < wallArea)
    {
        // Uniform sampling over the cylindrical wall.

        const G4double phi =
            CLHEP::twopi * G4UniformRand();

        const G4double z =
            H * (2.0 * G4UniformRand() - 1.0);

        position = G4ThreeVector(
            R * std::cos(phi),
            R * std::sin(phi),
            z
        );

        inward = G4ThreeVector(
            -std::cos(phi),
            -std::sin(phi),
            0.0
        );

        tangent1 = G4ThreeVector(
            -std::sin(phi),
            std::cos(phi),
            0.0
        );

        tangent2 = G4ThreeVector(
            0.0, 0.0, 1.0
        );
    }
    else
    {
        // Uniform sampling over either end cap.

        const G4double sign =
            (surface < wallArea + capArea)
            ? 1.0 : -1.0;

        const G4double radius =
            R * std::sqrt(G4UniformRand());

        const G4double phi =
            CLHEP::twopi * G4UniformRand();

        position = G4ThreeVector(
            radius * std::cos(phi),
            radius * std::sin(phi),
            sign * H
        );

        inward = G4ThreeVector(
            0.0, 0.0, -sign
        );

        tangent1 = G4ThreeVector(
            1.0, 0.0, 0.0
        );

        tangent2 = G4ThreeVector(
            0.0, 1.0, 0.0
        );
    }

    // Cosine-weighted incidence.
    // p(mu) = 2*mu, where mu = cos(theta).

    const G4double mu =
        std::sqrt(G4UniformRand());

    const G4double transverse =
        std::sqrt(1.0 - mu*mu);

    const G4double azimuth =
        CLHEP::twopi * G4UniformRand();

    const G4ThreeVector direction = (
        mu * inward
        + transverse * std::cos(azimuth) * tangent1
        + transverse * std::sin(azimuth) * tangent2
    ).unit();

    const G4ThreeVector startPosition =
        position - offset * direction;

    fParticleGun->SetParticlePosition(
        startPosition
    );

    fParticleGun->SetParticleMomentumDirection(
        direction
    );

    fParticleGun->GeneratePrimaryVertex(event);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

}  // namespace B1
