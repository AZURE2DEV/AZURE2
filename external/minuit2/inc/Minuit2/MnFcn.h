// @(#)root/minuit2:$Id$
// Authors: M. Winkler, F. James, L. Moneta, A. Zsenei   2003-2005

/**********************************************************************
 *                                                                    *
 * Copyright (c) 2005 LCG ROOT Math team,  CERN/PH-SFT                *
 *                                                                    *
 **********************************************************************/

#ifndef ROOT_Minuit2_MnFcn
#define ROOT_Minuit2_MnFcn

#include "Minuit2/MnConfig.h"
#include "Minuit2/MnMatrix.h"

namespace ROOT {

namespace Minuit2 {

class FCNBase;
/**
   Wrapper class to FCNBase interface used internally by Minuit.
   Apply conversion from calling the function from a Minuit Vector (MnAlgebraicVector) to a std::vector  for
   the function coordinates.
   The class counts also the number of function calls. By default counter start from zero, but a different value
   might be given if the class is  instantiated later on, for example for a set of different minimizaitons
   Normally the derived class MnUserFCN should be instantiated with performs in addition the transformatiopn
   internal-> external parameters
 */
class MnFcn {

public:
   /// constructor of
   explicit MnFcn(const FCNBase &fcn, int ncall = 0) : fFCN(fcn), fNumCall(ncall) {}

   virtual ~MnFcn();

   virtual double operator()(const MnAlgebraicVector &) const;
   unsigned int NumOfCalls() const { return fNumCall; }
   /// AZURE2 local change (docs/source/developer/architecture.rst): the caller's call limit (0: none), set by
   /// ModularFunctionMinimizer::Minimize before the seed, so that the seed's NegativeG2LineSearch and MnHesse stop there.
   void SetMaxCalls(unsigned int maxcalls) { fMaxCalls = maxcalls; }
   unsigned int MaxCalls() const { return fMaxCalls; }
   bool CallLimitReached() const { return fMaxCalls > 0 && NumOfCalls() >= fMaxCalls; }

   //
   // forward interface
   //
   double ErrorDef() const;
   double Up() const;

   const FCNBase &Fcn() const { return fFCN; }

private:
   const FCNBase &fFCN;

protected:
   mutable int fNumCall;

private:
   unsigned int fMaxCalls = 0;
};

} // namespace Minuit2

} // namespace ROOT

#endif // ROOT_Minuit2_MnFcn
