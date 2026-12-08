/* Copyright 2008-2014, Technische Universitaet Muenchen,
   Authors: Christian Hoeppner & Sebastian Neubert & Johannes Rauch

   This file is part of GENFIT.

   GENFIT is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published
   by the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   GENFIT is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with GENFIT.  If not, see <http://www.gnu.org/licenses/>.
*/

/** @addtogroup RKTrackRep
 * @{
 */

#pragma once

#include "AbsMaterialInterface.h"

class TGeoNavigator;


namespace genfit {

/**
 * @brief AbsMaterialInterface implementation for use with ROOT's TGeoManager.
 *
 * Thread safe and lock free: every thread navigates with its own TGeoNavigator, so
 * one instance can be shared by all threads (as MaterialEffects does) and material
 * lookup scales like the rest of the fit.
 *
 * Requirement for multi-threaded use: enable TGeo's multi-threaded mode once, on the
 * main thread, after the geometry has been closed and before worker threads start:
 *
 *   gGeoManager->SetMaxThreads(nThreads);  // nThreads >= number of worker threads
 *
 * TGeo then keeps the per-thread state of its shapes and voxel finders separately for
 * each thread. On the first call from a thread this class gives the thread its own
 * navigator (TGeoManager::AddNavigator()). ROOT does not synchronize that first-time
 * registration, so it is serialized here; it runs once per thread and never on the
 * navigation path. Navigation itself takes no lock.
 *
 * TGeo numbers threads in order of first use and never reuses a number, so a program
 * that starts more than nThreads (+1 for the main thread) navigating threads over its
 * lifetime must call TGeoManager::ClearThreadsMap() while no thread navigates, before
 * starting the next set; otherwise a fatal genfit::Exception is thrown.
 *
 * Without SetMaxThreads() TGeo has one navigator shared by all threads: the interface
 * then keeps the classic single-threaded behavior and must be used from one thread at
 * a time.
 */
class TGeoMaterialInterface : public AbsMaterialInterface {

 public:

  TGeoMaterialInterface() {};
  ~TGeoMaterialInterface(){;};

  /** @brief Initialize the navigator at given position and with given
      direction.  Returns true if the volume changed.
   */
  bool initTrack(double posX, double posY, double posZ,
                 double dirX, double dirY, double dirZ) override;

  Material getMaterialParameters() override;

  /** @brief Make a step (following the curvature) until step length
   * sMax or the next boundary is reached.  After making a step to a
   * boundary, the position has to be beyond the boundary, i.e. the
   * current material has to be that beyond the boundary.  The actual
   * step made is returned.
   */
  double findNextBoundary(const RKTrackRep* rep,
                          const M1x7& state7,
                          double sMax,
                          bool varField = true) override;

  // ClassDefOverride(TGeoMaterialInterface, 1);

 private:
  //! The calling thread's navigator of gGeoManager (registered on first use).
  static TGeoNavigator* navigator();
  //! Slow path of navigator(): first use of gGeoManager on the calling thread.
  static TGeoNavigator* registerThread();
};

} /* End of namespace genfit */
/** @} */
