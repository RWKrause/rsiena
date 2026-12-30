/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: StructuralRateEffect.cpp
 *
 * Description: This file contains the implementation of the class
 * StructuralRateEffect.
 *****************************************************************************/

#include "StructuralRateEffect.h"
#include "utils/Utils.h"
#include "network/OneModeNetwork.h"
#include "model/variables/NetworkVariable.h"
#include "model/variables/EffectValueTable.h"

namespace siena
{

/**
 * Constructor.
 * @param[in] pVariable the network variable this effect depends on
 * @param[in] type the type of this effect
 * @param[in] parameter the statistical parameter of this effect
 */
StructuralRateEffect::StructuralRateEffect(const NetworkVariable * pVariable,
	StructuralRateEffectType type,
	double parameter)
{
	this->lpVariable = pVariable;
	this->ltype = type;

	int possibleDegree = std::max(this->lpVariable->n(),
		this->lpVariable->m());
	double (*pFunction)(int) = identity;
	switch (this->ltype)
	{
		case INVERSE_OUT_DEGREE_RATE:
		case INVERSE_IN_DEGREE_RATE:
		case INVERSE_RECIPROCAL_DEGREE_RATE:
			pFunction = invertor;
			break;
		case LOG_OUT_DEGREE_RATE:
		case LOG_IN_DEGREE_RATE:
		case LOG_RECIPROCAL_DEGREE_RATE:
			pFunction = logarithmer;
			break;
		default:
			break;
	}
	this->lpTable = new EffectValueTable(possibleDegree, pFunction);
	this->lpTable->parameter(parameter);
}

/**
 * Destructor.
 */
StructuralRateEffect::~StructuralRateEffect()
{
	delete this->lpTable;
	this->lpTable = 0;
}

/**
 * Returns the contribution of this effect for the given actor.
 */
double StructuralRateEffect::value(int i) const
{
	Network * pNetwork = this->lpVariable->pNetwork();

	switch (this->ltype)
	{
		case OUT_DEGREE_RATE:
		case INVERSE_OUT_DEGREE_RATE:
		case LOG_OUT_DEGREE_RATE:
			return this->lpTable->value(pNetwork->outDegree(i));

		case IN_DEGREE_RATE:
		case INVERSE_IN_DEGREE_RATE:
		case LOG_IN_DEGREE_RATE:
			return this->lpTable->value(pNetwork->inDegree(i));

		case RECIPROCAL_DEGREE_RATE:
		case INVERSE_RECIPROCAL_DEGREE_RATE:
		case LOG_RECIPROCAL_DEGREE_RATE:
			return this->lpTable->value(
				(((OneModeNetwork *) pNetwork)->reciprocalDegree(i)));

		case OUT_ISOLATE_RATE:
		case IN_ISOLATE_RATE:
		case ISOLATE_RATE:
			return this->lpTable->value(this->isolateIndicator(i));
	}

	throw std::logic_error("Unexpected structural rate effect type");
}

/**
 * Returns the statistic of this effect for the given actor: the derivative
 * of the log of value(i) with respect to the parameter (value(i) is
 * exp(parameter * statistic(i))). Used for maximum likelihood scores.
 */
double StructuralRateEffect::statistic(int i) const
{
	Network * pNetwork = this->lpVariable->pNetwork();

	switch (this->ltype)
	{
		case OUT_DEGREE_RATE:
			return identity(pNetwork->outDegree(i));
		case INVERSE_OUT_DEGREE_RATE:
			return invertor(pNetwork->outDegree(i));
		case LOG_OUT_DEGREE_RATE:
			return logarithmer(pNetwork->outDegree(i));
		case IN_DEGREE_RATE:
			return identity(pNetwork->inDegree(i));
		case INVERSE_IN_DEGREE_RATE:
			return invertor(pNetwork->inDegree(i));
		case LOG_IN_DEGREE_RATE:
			return logarithmer(pNetwork->inDegree(i));
		case RECIPROCAL_DEGREE_RATE:
			return identity(
				((OneModeNetwork *) pNetwork)->reciprocalDegree(i));
		case INVERSE_RECIPROCAL_DEGREE_RATE:
			return invertor(
				((OneModeNetwork *) pNetwork)->reciprocalDegree(i));
		case LOG_RECIPROCAL_DEGREE_RATE:
			return logarithmer(
				((OneModeNetwork *) pNetwork)->reciprocalDegree(i));
		case OUT_ISOLATE_RATE:
		case IN_ISOLATE_RATE:
		case ISOLATE_RATE:
			return this->isolateIndicator(i);
	}

	throw std::logic_error("Unexpected structural rate effect type");
}

/**
 * Returns 1 if the given actor has outdegree 0 (OUT_ISOLATE_RATE), indegree 0
 * (IN_ISOLATE_RATE), or both (ISOLATE_RATE), and 0 otherwise.
 */
int StructuralRateEffect::isolateIndicator(int i) const
{
	const Network * pNetwork = this->lpVariable->pNetwork();

	switch (this->ltype)
	{
		case OUT_ISOLATE_RATE:
			return pNetwork->outDegree(i) == 0;
		case IN_ISOLATE_RATE:
			return pNetwork->inDegree(i) == 0;
		case ISOLATE_RATE:
			return pNetwork->outDegree(i) == 0 && pNetwork->inDegree(i) == 0;
		default:
			throw std::logic_error("Not an isolate rate effect");
	}
}

/**
 * Stores the parameter for the structural rate effect.
 */
void StructuralRateEffect::parameter(double parameterValue)
{
	this->lpTable->parameter(parameterValue);
}

/**
 * Returns the parameter for the structural rate effect.
 */
double StructuralRateEffect::parameter() const
{
	return this->lpTable->parameter();
}

}
