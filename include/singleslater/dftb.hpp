/* 
 *  This file is part of the Chronus Quantum (ChronusQ) software package
 *  
 *  Copyright (C) 2014-2022 Li Research Group (University of Washington)
 *  
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *  
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *  
 *  You should have received a copy of the GNU General Public License along
 *  with this program; if not, write to the Free Software Foundation, Inc.,
 *  51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *  
 *  Contact the Developers:
 *    E-Mail: xsli@uw.edu
 *  
 */
#pragma once

#include <chronusq_sys.hpp>
#include <singleslater.hpp>
#include <basisset/basisset_util.hpp>
#include <cqlinalg/blasext.hpp>
#include <util/timer.hpp>
#include <dft.hpp>

// KS_DEBUG_LEVEL == 1 - Timing
#ifndef KS_DEBUG_LEVEL
#  define KS_DEBUG_LEVEL 0
#endif

namespace ChronusQ {


  /**
   *  \breif The DFTB class.
   *
   *  Specializes the SingleSlater class for a DFTB description of the
   *  many-body wave function
   */ 
  template <typename MatsT, typename IntsT>
  class DFTB : virtual public SingleSlater<MatsT,IntsT>,
    public std::enable_shared_from_this<DFTB<MatsT,IntsT>> {

  protected:

    // Useful typedefs
    typedef MatsT*                    oper_t;
    typedef std::vector<oper_t>       oper_t_coll;
    typedef std::vector<oper_t_coll>  oper_t_coll2;

  public:

    std::shared_ptr<DFTB<MatsT,IntsT>> getPtr(){ return this->shared_from_this(); }


    IntegrationParam intParam; ///< Numerical integration controls

   std::shared_ptr<cqmatrix::PauliSpinorMatrices<IntsT>> VXC; ///< VXC terms

    // Current Timings
    double VXCDur;

    // Inherit ctors from SingleSlater<T>

    template <typename... Args>
    DFTB(std::string funcName,
      std::vector<std::shared_ptr<DFTFunctional>> funclist,
      MPI_Comm c, IntegrationParam ip,
      Molecule &mol, BasisSet &basis,
      std::shared_ptr<Integrals<IntsT>> aoi, Args... args) : 
      SingleSlater<MatsT,IntsT>(c,mol,basis,aoi,args...),
      WaveFunctionBase(c,mol,basis,args...),
      QuantumBase(c,args...) {

      // Append HF tags to reference names
      if(this->nC != 2) {
        CErr("Two component spinors are required for DFTB!");
      }
    }; // DFTB constructor


    template <typename... Args>
    DFTB(std::string rL, std::string rS, std::string funcName,
      std::vector<std::shared_ptr<DFTFunctional>> funclist,
      MPI_Comm c, IntegrationParam ip, 
      Molecule &mol, BasisSet &basis,
      std::shared_ptr<Integrals<IntsT>> aoi, Args... args) : 
      SingleSlater<MatsT,IntsT>(c,mol,basis,aoi,args...),
      WaveFunctionBase(c,mol,basis,args...),
      QuantumBase(c,args...), isGGA_(false) {

    }; // DFTB constructor


    // Copy and Move ctors
      
    template <typename MatsU> 
      DFTB(const DFTB<MatsU,IntsT> &other, int dummy = 0); 
    template <typename MatsU> 
      DFTB(DFTB<MatsU,IntsT> &&other, int dummy = 0);
    DFTB(const DFTB<MatsT,IntsT> &other);
    DFTB(DFTB<MatsT,IntsT> &&other);


    /**
     *  \brief Kohn-Sham specialization of formFock
     *
     *  Compute VXC and increment the fock matrix
     */  
    virtual void formFock(EMPerturbation &pert, bool increment = false, double HFX = 0.) {

      // SingleSlater<MatsT,IntsT>::formFock(pert,increment,xHFX);
      // Todo shiv make sure we don't want anything from the SingleSlater::formFock


      // for now store values here

      // formMulliken

      // form Hamiltonian
      
    }; // formFock

    /**
     *  \brief Kohn-Sham specialization of getGrad
     */
    std::vector<double> getGrad(EMPerturbation& pert, bool equil, bool saveInts, double xHFX = 1.) {
      CErr("NYI");
    }


    /**
     *  \brief Kohn-Sham specialization of computeEnergy
     *
     *  Compute EXC and add it to the HF energy 
     */
    using QuantumBase::computeEnergy;
    virtual void computeEnergy() {

      SingleSlater<MatsT,IntsT>::computeEnergy();
      // Add EXC in the total energy
      this->totalEnergy += XCEnergy;

      //std::cout << std::setprecision(16) << "XC Energy in computeEnergy(): " << this->XCEnergy << std::endl;
        
    }; // computeEnergy



    virtual void printFockTimings(std::ostream &out) {
  
      out << "    Fock Timings:\n";
      out << "      Wall time G[D] = " << std::setw(8)
          << std::setprecision(5)  << std::scientific
          << this->GDDur << " s\n";
      out << "      Wall time VXC  = " << std::setw(8)
          << std::setprecision(5)  << std::scientific
          << VXCDur << " s\n\n";
  
  
    }; // SingleSlater<T>::printFockTimings





    // KS specific functions
    // See include/singleslater/kohnsham/vxc.hpp for docs.

    // VXC
    void formVXC(EMPerturbation&); 

    void formEXCGradient();

    // SCF Functions
    void buildOrbitalModifierOptions();

  }; // class DFTB


}; // namespace ChronusQ

