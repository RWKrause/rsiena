/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: SquaredDegreeBehaviorEffect.cpp
 *
 * Description: This file contains the implementation of the
 * SquaredDegreeBehaviorEffect class.
 *****************************************************************************/

#include <stdexcept>
#include "SquaredDegreeBehaviorEffect.h"
#include "network/Network.h"
#include "network/OneModeNetwork.h"
#include "data/Data.h"
#include "data/NetworkLongitudinalData.h"
#include "model/EffectInfo.h"

using namespace std;

namespace siena
{

/**
 * Constructor.
 */
SquaredDegreeBehaviorEffect::SquaredDegreeBehaviorEffect(
	const EffectInfo * pEffectInfo, DegreeType type) :
	NetworkDependentBehaviorEffect(pEffectInfo)
{
	this->ltype = type;
}


/**
 * Initializes this effect.
 */
void SquaredDegreeBehaviorEffect::initialize(const Data * pData,
	State * pState, int period, Cache * pCache)
{
	NetworkDependentBehaviorEffect::initialize(pData, pState, period, pCache);
	this->setCentering(pData);
}


/**
 * Initializes this effect.
 */
void SquaredDegreeBehaviorEffect::initialize(const Data * pData,
	State * pState, State * pSimulatedState, int period, Cache * pCache)
{
	NetworkDependentBehaviorEffect::initialize(pData, pState, pSimulatedState,
		period, pCache);
	this->setCentering(pData);
}


/**
 * The centering constant is the average degree of the network over all
 * observations.
 */
void SquaredDegreeBehaviorEffect::setCentering(const Data * pData)
{
	string networkName = this->pEffectInfo()->interactionName1();
	NetworkLongitudinalData * pNetworkData = pData->pNetworkData(networkName);
	if (!pNetworkData)
	{
		throw logic_error("Network '" + networkName + "' expected in " +
			this->pEffectInfo()->effectName());
	}
	switch (this->ltype)
	{
	case OUT_DEGREE:
		this->lcentering = pNetworkData->averageOutDegree();
		break;
	case IN_DEGREE:
		this->lcentering = pNetworkData->averageInDegree();
		break;
	case RECIPROCAL_DEGREE:
		this->lcentering = pNetworkData->averageReciprocalDegree();
		break;
	}
}


/**
 * Returns (d_i - c)^2 for the given actor in the current network.
 */
double SquaredDegreeBehaviorEffect::squaredCenteredDegree(int actor) const
{
	const Network * pNetwork = this->pNetwork();
	double degree = 0;
	switch (this->ltype)
	{
	case OUT_DEGREE:
		degree = pNetwork->outDegree(actor);
		break;
	case IN_DEGREE:
		degree = pNetwork->inDegree(actor);
		break;
	case RECIPROCAL_DEGREE:
	{
		const OneModeNetwork * pONetwork =
			dynamic_cast<const OneModeNetwork *>(pNetwork);
		if (!pONetwork)
		{
			throw runtime_error("One-mode network expected in " +
				this->pEffectInfo()->effectName());
		}
		degree = pONetwork->reciprocalDegree(actor);
		break;
	}
	}
	double centered = degree - this->lcentering;
	return centered * centered;
}


/**
 * Calculates the change in the statistic corresponding to this effect if
 * the given actor would change his behavior by the given amount.
 */
double SquaredDegreeBehaviorEffect::calculateChangeContribution(int actor,
	int difference)
{
	return difference * this->squaredCenteredDegree(actor);
}


/**
 * Returns the statistic corresponding to the given ego with respect to the
 * given values of the behavior variable.
 */
double SquaredDegreeBehaviorEffect::egoStatistic(int ego,
	double * currentValues)
{
	return currentValues[ego] * this->squaredCenteredDegree(ego);
}


/**
 * Returns the statistic corresponding to the given ego as part of
 * the endowment function with respect to the initial values of a
 * behavior variable and the current values (as for outdeg).
 */
double SquaredDegreeBehaviorEffect::egoEndowmentStatistic(int ego,
	const int * difference, double * currentValues)
{
	double statistic = 0;
	if (difference[ego] > 0)
	{
		statistic -= difference[ego] * this->squaredCenteredDegree(ego);
	}
	return statistic;
}

}
