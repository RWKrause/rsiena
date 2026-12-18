/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: SquaredDegreeBehaviorEffect.h
 *
 * Description: This file contains the definition of the
 * SquaredDegreeBehaviorEffect class.
 *****************************************************************************/

#ifndef SQUAREDDEGREEBEHAVIOREFFECT_H_
#define SQUAREDDEGREEBEHAVIOREFFECT_H_

#include "NetworkDependentBehaviorEffect.h"

namespace siena
{

/**
 * The behavior effects outdeg2, indeg2 and recipDeg2:
 * s_i(x) = v_i (d_i - c)^2, with d_i the out-degree, in-degree or
 * reciprocated degree of i and c its average over all observations.
 */
class SquaredDegreeBehaviorEffect : public NetworkDependentBehaviorEffect
{
public:
	enum DegreeType
	{
		OUT_DEGREE, IN_DEGREE, RECIPROCAL_DEGREE
	};

	SquaredDegreeBehaviorEffect(const EffectInfo * pEffectInfo,
		DegreeType type);

	virtual void initialize(const Data * pData,
		State * pState, int period, Cache * pCache);
	virtual void initialize(const Data * pData,
		State * pState, State * pSimulatedState, int period, Cache * pCache);

	virtual double calculateChangeContribution(int actor,
		int difference);
	virtual double egoEndowmentStatistic(int ego, const int * difference,
		double * currentValues);
	virtual double egoStatistic(int ego, double * currentValues);

private:
	void setCentering(const Data * pData);
	double squaredCenteredDegree(int actor) const;

	DegreeType ltype;
	double lcentering {};
};

}

#endif /*SQUAREDDEGREEBEHAVIOREFFECT_H_*/
