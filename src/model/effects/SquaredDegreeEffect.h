/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: SquaredDegreeEffect.h
 *
 * Description: This file contains the definition of the
 * SquaredDegreeEffect class.
 *****************************************************************************/

#ifndef SQUAREDDEGREEEFFECT_H_
#define SQUAREDDEGREEEFFECT_H_

#include <string>
#include "NetworkEffect.h"

namespace siena
{

/**
 * The squared centered degree effects outAct2, inAct2, inPop2, outPop2,
 * reciAct2 and reciPop2. With d the degree named by the effect (of ego for
 * the activity effects, of alter for the popularity effects) and c the
 * average of that degree over all observations,
 * s_i(x) = sum_j x_ij (d - c)^2,
 * the square of the tie statistic of the centered effects (outAct.c etc.).
 */
class SquaredDegreeEffect : public NetworkEffect
{
public:
	enum DegreeType
	{
		OUT_ACT, IN_ACT, IN_POP, OUT_POP, RECI_ACT, RECI_POP
	};

	SquaredDegreeEffect(const EffectInfo * pEffectInfo, DegreeType type);

	using NetworkEffect::initialize;
	virtual void initialize(const Data * pData, State * pState, int period,
		Cache * pCache);
	virtual double calculateContribution(int alter) const;
	SIENA_DECLARE_NETWORK_BATCH_CONTRIBUTIONS

protected:
	virtual double tieStatistic(int alter);

private:
	double squaredCentered(double degree) const;
	int reciprocalDegree(int actor) const;

	DegreeType ltype;
	double lcentering {};
	std::string lvariableName {};
};

}

#endif /*SQUAREDDEGREEEFFECT_H_*/
